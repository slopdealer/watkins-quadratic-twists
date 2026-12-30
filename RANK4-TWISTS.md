# Six rank-four curves and a uniform criterion for all their quadratic twists

For each curve in the table and **every** quadratic twist $F$, including the curve itself,

$$
          v_2(m_F)\ \ge\ s(F)+\omega(N_F)-1
                      \ \ge\ \operatorname{rank}F(\mathbb Q)+1 ,
           \qquad s(F)=\dim_{\mathbb F_2}\operatorname{Sel}_2(F/\mathbb Q).
$$

Both inequalities are equalities at conductor 614,066. The first is also an equality at conductor 556,838. None of the six meets all of [Allen's Theorem 1.2 hypotheses](https://patrick-allen.github.io/research/watkins.pdf#page=2). The proof uses the degree formula and a cubic descent.

| $N$ | Minimal model $[a_1,a_2,a_3,a_4,a_6]$ | $\Delta$ | $m$ | $v_2(m)$ | $\omega(N)$ |
|---:|---|---:|---:|---:|---:|
|556838|$[1,0,1,-35,90]$|$-1113676$|270528|6|3|
|614066|$[1,-1,0,-34,64]$|$1228132$|558688|5|2|
|709111|$[0,1,1,-534,4578]$|$-9218443$|807360|6|2|
|723211|$[0,1,1,-22,50]$|$-723211$|244544|6|2|
|773926|$[1,-1,1,-762,8505]$|$-1585000448$|4405248|11|2|
|787882|$[1,0,1,-103,462]$|$-26787988$|966144|9|3|

The rank and Selmer calculations below use [an elementary replay](code/rank4_twists.py). The exact modular degrees use [the squarefree norm formula](DEGREE-SUM.md) with interval arithmetic, prime traces, singleton isogeny tests and the squarefree Manin theorem. The two computations meet at the inequality in §1.

## 1. A sufficient condition on one semistable curve

Let $E/\mathbb Q$ be semistable with $E(\mathbb Q)[2]=0$. Write $K=\mathbb Q(\theta)$ for the cubic field with

$$
 f(X)=X^3+b_2X^2+8b_4X+16b_6,\qquad f(\theta)=0
$$

from a global minimal equation. Here $X=4x$, $Y=4(2y+a_1x+a_3)$ give $Y^2=f(X)$. Set $\rho=\dim\mathrm{Cl}(K)/2$, $u=1+[\Delta>0]$. Form a set $U$ as follows.

* At an odd multiplicative prime take the two roots reducing to the double root. Include the prime if their quadratic algebra is unramified or split. Equivalently the minimal discriminant valuation is even.
* At two, if $b_2$ is odd, apply the same test to the two roots reducing to zero. This uses the quadratic **algebra**, since even valuation alone would include some ramified quadratic fields at 2. If $b_2$ is even leave 2 out.

Put $H=\rho+u+|U|$. For a fundamental discriminant $D$ (allow $1$), let $F=E^D$, $a=v_2(D)$, $Q$ the odd primes dividing $D$ away from $N$, and $T$ the odd primes common to $D,N$. Write $V=v_2(m/c^2)$ with the positive differential multiplier $c$ as in [TWISTS](TWISTS.md), and use $g_q,t_q$ of that note. Then

$$
 {V(F)-s(F)\ \ge\ V(E)-H+
    \sum_{q\in Q}(g_q-t_q)+2|T|+3[2\mid D]+2[2\mid N,\ a=3].}       \tag{1}
$$

Consequently $V(E)\ge H+\omega(N)-1$ suffices for the first inequality at the start of the note for all twists. Indeed $g_q-t_q\ge1$ and $\omega(N_F)=\omega(N)+|Q|+[2\nmid N,\ 2\mid D]$. The multiplier is integral, so $v_2(m_F)\ge V(F)$. None of the old multiplicative primes disappears.

## 2. The two roots reducing together

Write $d$ for the squarefree integer in the squareclass of $D$. By the cubic descent of [PROOFS §1](PROOFS.md), the twist has monic cubic $d^3f(X/d)$, the Selmer group embeds in the square-norm classes of $K^\times/K^{\times2}$, and at each completion its classes have representatives $X-d\theta$. The kernel of all finite valuation parities has dimension at most $\rho+u$ by the ideal class exact sequence and the unit theorem. We claim

$$
                 s(F)\le H+\sum_{q\in Q} t_q+|T|+[a=3].             \tag{2}
$$

At any prime $\ell$ with $h$ primes above it the dimension of the parity image is at most $h-1$. The dot product with the residue degrees is zero by the square norm, and at least one such degree is odd. If $v_\ell(X)<0$, the leading term gives even $v_\ell(X)$ and all the parities vanish. Hence assume $X$ integral.

At odd good primes away from $D$ the polynomial is separable modulo $\ell$, so a nonunit can occur only on a single linear factor, and the norm forces its valuation even. At $q\in Q$ use $h-1=t_q$.

At an odd node the cubic has a simple and a double root modulo $\ell$ because $c_4$ is a unit. At two, $b_2$ odd gives $f\bmod2=X^2(X+1)$. In both situations Hensel separates the simple root. The other quadratic algebra has discriminant squareclass $\Delta$, since the square of the resultant and the passage from $E$ to $f$ do not change this squareclass. For $\ell\nmid d$ the simple factor has even valuation. Indeed if it is a nonunit, both remaining factors are units, so the norm forces even parity. On the remaining pair the possibilities are now exhaustive.

| Quadratic algebra | Parities allowed on that pair by the norm | Dimension at most |
|---|---|---:|
| Split | Two equal bits | 1 |
| Unramified field | A single bit of residue degree two | 1 |
| Ramified field | A single bit of residue degree one, forced to zero | 0 |

When $\ell\mid d$ the same norm bound $h-1$ costs at most **one more** in each row. At 2 this change needs even $d$, hence $a=3$. In particular the factor 4 in a fundamental discriminant of valuation two does not consume an extra parity.

Finally $b_2$ even implies good reduction at two by semistability, since $c_4$ is even. Then $a_1$ is even and $a_3$ odd by the discriminant formula. The Newton polygon of $f$ has a single slope $-4/3$, using $4\mid b_2$, $2\mid b_4$ and $2\nmid b_6$. This gives one totally ramified prime, with zero parity contribution even in an even twist. This proves (2).

## 3. The degree budget

At the odd places [TWISTS §1](TWISTS.md) gives $\sum_{q\in Q}g_q+\sum_{p\in T}v_2(p^2-1)$, with every term in the second sum at least three. The dyadic change vanishes for $a=0$. For $2\mid N$ and $a>0$ the same note, §4, gives $3a-3$ from the index, removed Euler factor and area. This calculation only needs multiplicative reduction.

For good reduction at two and $a>0$, twisting the unramified representation gives conductor exponent $2a$. The index contributes $2a-1$. At $z=2$ the old squared-coefficient Euler series is $12/(9-a_2(f_E)^2)$, where $a_2(f_E)$ denotes the newform coefficient. Removing it costs at most two. The area contributes $(v_2(\Delta_F)-v_2(\Delta_E))/6$. This is positive by additive reduction and congruent to $a$ modulo two, since $\Delta_F/\Delta_E$ is $D^6$ times a twelfth power. Hence it is at least two for $a=2$, at least one for $a=3$. The net increase is at least three or four respectively. Subtract (2) to obtain (1).

## 4. Verifying the six bases

Run **python code/rank4_twists.py** from the top of the archive. It uses the [six models and points](data/rank4_certified.json) and Python's standard library. The script checks $N=\operatorname{rad}|\Delta|$ and $\gcd(c_4,N)=1$ on the displayed integral equations, proving minimality and semistability. Each cubic is irreducible by reduction modulo a prime. Evaluating the squareclasses $4x-\theta$ on degree-one primes as in [ranks.py](code/ranks.py) proves independence of four points on each base. Their exact coordinates and the primes used in the tests are in the JSON file.

| $N$ | $\operatorname{disc}K$ | $U$ | Minkowski cutoff | Columns | Independent relations | $\rho$ upper bound | $u$ | $H$ upper bound |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
|556838|$-278419$|2|157|31|29|2|1|4|
|614066|$307033$|2|124|29|28|1|2|4|
|709111|$-218188$|13|139|33|31|2|1|4|
|723211|$-2892844$|empty|504|97|94|3|1|4|
|773926|$-386963$|2|185|37|35|2|1|4|
|787882|$-92692$|17|91|27|25|2|1|4|

The class group computation needs care at two. The script specifies a small cubic $g$ and rational polynomial expression for $\theta$ in its root $y$. Substitution and irreducibility prove the field identification. The odd part of $\operatorname{disc}g$ is squarefree. The dyadic exponent of the field discriminant is two for a tame totally ramified cubic. In the other four cases the linear factor gives a quadratic algebra with odd squareclass representative. The exponent is zero for a split algebra or unramified field and two for a ramified field with odd squareclass representative. This verifies the indicated field discriminants. In particular it allows $2\mid[\mathcal O_K : \mathbb Z[y]]$.

Use the upward-rounded Minkowski bound as in [PROOFS §2](PROOFS.md). At odd primes $p$ through that bound, degree-one primes correspond to roots of $g$ modulo $p$. A degree-two prime is eliminated by $(p)$, a totally inert prime is principal, and three distinct degree-one primes give a sum relation. At a ramified odd prime the discriminant valuation is one, so the simple prime class vanishes modulo two by the factorization of $(p)$. Coprime pairs $(i,j)$ with $|N(i-jy)|$ smooth over the chosen primes give relations. At any odd prime dividing this norm the sole possible divisor is the prime of the root $i/j$, and the norm exponent is its valuation.

At two, lift roots of $g$ modulo $2^{40}$. Each derivative has valuation at most four at the solutions here, so Hensel gives correct roots modulo $2^{36}$. Every rational dyadic root is integral and appears in the search. Denote $v_2(N(i-jy))$ by $e<36$ for the relations considered. The valuation on each linear factor is determined by that root to the given precision. The script reduces the following contributions modulo two.

* In the totally ramified cubic the prime class vanishes because its cube is principal.
* In the split case with valuations $x,y',z$, the relation from $(2)$ leaves entries $x+z,y'+z$.
* In type one plus unramified two, let $x$ be the linear valuation. The two prime classes agree modulo two, giving $x+(e-x)/2$.
* In type one plus ramified two the linear class vanishes. The ramified valuation is $e-x$.

Binary elimination yields the displayed upper bounds. With four independent points, $4\le r\le s\le H\le4$ in each case. Thus even the class bounds are exact and $\mathrm{Sha}[2]=0$ for all six. Together with the independently isolated degrees, this proves the stated result. The condition on $H$ is sufficient. It is not assumed to hold for an arbitrary semistable curve.
