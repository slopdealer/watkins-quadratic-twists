# A lower bound for the surplus in every quadratic twist family

Theorems A and B use classical results. Section 4 also uses Patrick Allen’s Theorem 1.2.

For a rational elliptic curve $E$ let $m$ be the minimum degree of a rational parametrization from $X_0(N)$ to this particular target. Write $c$ for the positive absolute value of the coefficient of the pullback of a Néron differential against the normalized newform differential. Set

$$
 V(E)=v_2(m/c^2),\qquad
 s(E)=\dim_{\mathbb F_2}\operatorname{Sel}_2(E/\mathbb Q)
       -\dim_{\mathbb F_2} E(\mathbb Q)[2],
 \qquad b(E)=v_2(m)-r(E).
$$

The 2-Selmer rank $s$ subtracts the dimension of rational 2-torsion. The Kummer injection gives $s\ge r$. Integrality of the Manin constant gives $v_2(m)\ge V$. This works for any target, since the optimal parametrization has integral multiplier and so does an isogeny between Néron differentials. For background see [Esparza-Lozano and Pasten, §2](https://arxiv.org/pdf/2102.04185) and [Česnavičius, Neururer and Saha](https://ems.press/journals/jems/articles/12390825).

Use a signed fundamental discriminant $D$, including $1$ for the identity, and let $d$ be its squarefree representative. Write $E^D$ for the quadratic twist. Let $\omega$ count distinct prime divisors of the absolute value. For each odd good prime set

$$
 t_q=\dim_{\mathbb F_2} E(\mathbb F_q)[2],\qquad
 g_q=v_2((q-1)(q+1-a_q)(q+1+a_q)).
$$

## 1. Comparing local contributions

**Degree.** Integration of the pulled back volume form gives

$$
 m/c^2=4\pi^2\|f\|_N^2/\operatorname{area}(E),
$$

using the unnormalized Petersson norm and the covolume for the Néron differential. For a twist the old area divided by the new one is $|\Delta_{\mathrm{new}}/\Delta_{\mathrm{old}}|^{1/6}$ for minimal discriminants. Indeed, their complex lattices are homothetic, discriminants have weight 12 and covolumes scale by the squared absolute value. This sixth root is rational for quadratic twists, since the discriminant changes by the sixth power of a twist parameter times a twelfth power. An unramified twist at 2 keeps the minimal discriminant valuation there, by unramified base change for minimal models.

The Rankin–Selberg residue formula writes the norm squared as a universal constant times
$I_N\operatorname{Res}_{z=2}\sum_{n\ge1} a_n^2 n^{-z}$, where $I_N=N\prod_{p\mid N}(1+1/p)$. The squared coefficients at a prime unramified in the twisting character stay the same, including at bad primes. At a prime $p$ the local series $\sum_{k\ge0}a_{p^k}^2 X^k$ is

$$
 R_p(X)=\begin{cases}
 (1+pX)/\big((1-pX)((1+pX)^2-a_p^2X)\big)&\text{good},\\
 (1-X)^{-1}&\text{multiplicative},\\
 1&\text{additive}.
 \end{cases}
$$

The first line follows by summing the Hecke recurrence, and the other two follow from the local Euler factors. Hence each changed prime contributes the ratio of its local index factors times $R_{\mathrm{new}}(p^{-2})/R_{\mathrm{old}}(p^{-2})$. This calculation is also the basis of [Delaunay's norm formula](https://www.numdam.org/item/JTNB_2003__15_3_673_0/) and [Esparza-Lozano and Pasten, Lemma 3.1](https://arxiv.org/pdf/2102.04185). We keep the local terms and use the normalized degree so the new Manin constant cancels.

* At a new odd prime $q$ of ramification, good reduction becomes additive of conductor exponent 2. The norm ratio is $q(q+1)/R_q(q^{-2})=(q-1)((q+1)^2-a_q^2)/q$. Its contribution to $V$ is exactly $g_q$.
* At an old odd multiplicative prime $p$ of ramification, the conductor exponent goes from 1 to 2. The ratio is $p(1-p^{-2})$, contributing $v_2(p^2-1)\ge3$.
* At an odd prime staying additive with unchanged conductor exponent, the ratio is 1.

For example, the first two conductor assertions follow by tensoring the good or unramified Steinberg Weil–Deligne representation with a ramified tame quadratic character. Inertia then has no fixed vectors and Swan conductor zero. No assertion about an arbitrary additive-to-additive twist is needed.

**Selmer group.** Identify the two Galois modules of 2-torsion via twisting. For the two curves $F,F'$ let $L_v,L'_v$ be their local Kummer images in the common $H^1(\mathbb Q_v,F[2])$. Localize $\operatorname{Sel}_2(F')$ in $\bigoplus_v L'_v/(L'_v\cap L_v)$. Its kernel lies in $\operatorname{Sel}_2(F)$, so

$$
 s(F')-s(F)\le\sum_v \dim L'_v/(L'_v\cap L_v).
$$

At odd places of good reduction unramified in the twist the images coincide. At odd places $\dim L'_v=\dim F(\mathbb Q_v)[2]$, since multiplication by 2 is invertible on an open pro-$p$ subgroup. At 2 add one to that dimension, from the rank-one open $\mathbb Z_2$ subgroup. At infinity the cost is at most one, zero for a connected real locus. See [Mazur and Rubin, Lemmas 2.2 and 2.9–2.11](https://arxiv.org/pdf/0904.3709).

At a new odd prime, reduction identifies local rational 2-torsion with the rational 2-torsion of the special fiber. Thus the cost is at most $t_q$. Both $q+1-a_q$ and $q+1+a_q$ are divisible by $2^{t_q}$, as the two finite-field twists have the same rational 2-torsion. Consequently

$$
 {g_q-t_q\ge v_2(q-1)+t_q\ge1.}
$$

An odd trace and $q\equiv3\bmod4$ give exactly one, with zero possible local Selmer growth. This is the reason to search for these primes in a falsification attempt.

## 2. Uniformity within a fixed twist family

**Theorem A.** For every fixed $E/\mathbb Q$ there is a constant $C_E$ such that, for every $D$,

$$
 b(E^D)\ \ge\ V(E^D)-s(E^D)\
 \ge \sum_{\substack{q\mid D\\ q\nmid 2N}}(g_q-t_q)-C_E
 \ \ge \omega(D)-\omega(2N)-C_E.
$$

This includes curves with trivial rational 2-torsion. No rank parity assumption or finiteness of a Tate–Shafarevich group is used.

**Proof.** Factor $D=D_0\prod_{q\mid D,\ q\nmid 2N}q^*$, where $q^*=(-1)^{(q-1)/2}q$. The possible $D_0$ form a finite set of fundamental discriminants supported on $2N$. Put $F=E^{D_0}$. The remaining character is unramified at every prime dividing $2N$. The numbers $g_q,t_q$ are unchanged on replacing $E$ by $F$ at each of the new odd primes. By §1 the normalized valuation increases by exactly $\sum g_q$. The Selmer dimension increases by at most $\sum t_q+2\omega(N_{\mathrm{odd}})+4$, allowing two per old odd bad prime, three at 2 and one at infinity. Thus one can take

$$
 C_E=2\omega(N_{\mathrm{odd}})+4+
       \max_{D_0}\max(0,s(E^{D_0})-V(E^{D_0})).
$$

This proves the assertion. In fact the bound applies to the normalized degree against the **full** Selmer dimension after adjusting the constant by at most two. $\square$

For any fixed integer $M$, twists with $b<M$ have a bounded number of prime factors. The classical fixed-almost-prime bound gives at most $O_{E,M}(X(1+\log\log X)^{L}/\log X)$ such $|D|\le X$ for a fixed $L$. Thus the surplus tends to infinity in density over all twists of each base. This gives no conditional density among twists of rank at least two, and the constant depends on the base. Section 3 ensures that high-rank examples actually occur.

**Sharp coefficient.** One cannot replace the coefficient 1 of $\omega(D)$ by any larger fixed number for all twists, even allowing an arbitrary additive constant per base. Take $433\mathrm{a}1$ in [the explicit calculations](PROOFS.md), with $V=2$, discriminant $-433$, and no rational 2-torsion. Its 2-division field is an $S_3$ extension with quadratic subfield $\mathbb Q(\sqrt{-433})$, disjoint from $\mathbb Q(i)$. By Chebotarev infinitely many good $q\equiv3\bmod4$ act by a 3-cycle on the roots, so $t_q=0$, $g_q=1$. Products of $k$ distinct such $q^*$ give $V=2+k$. The twist still has good reduction at 2 and no rational 2-torsion, so $v_2(m)=V$ by the following observation. Thus $b\le2+k$. This sharpness statement imposes no rank threshold.

If $4\nmid N$ then the optimal Manin multiplier is odd by [Česnavičius, Theorem 1.2](https://arxiv.org/pdf/1703.02951). When $E(\mathbb Q)[2]=0$, a minimum-degree isogeny from the optimal curve to the target has odd degree. Its kernel is cyclic since a noncyclic kernel contains a full $E_0[\ell]$ and allows removal of a multiplication map. An even cyclic kernel would give a rational order-two subgroup on the target via the dual. The pullbacks on differentials for dual isogenies multiply to the degree, so this multiplier is odd too.

## 3. Many twists of rank at least two

**Theorem B.** Suppose $j(E)\notin\{0,1728\}$. For each fixed $M\ge1$ and all sufficiently large $X$, there are

$$
 \gg_{E,M} X^{1/7}/\log X
$$

distinct fundamental discriminants $|D|\le X$ for which $r(E^D)\ge2$, $V(E^D)-s(E^D)\ge M$, and at least three distinct odd prime squares divide the conductor. In particular these examples are outside both proposed exceptions.

**Proof.** Write $f(x)=x^3+Ax+B$ with integral $A,B$, $AB\ne0$, and denote the three distinct roots by $e_1,e_2,e_3$. Use the Mestre construction underlying [Stewart and Top, Theorem 3](https://www.math.rug.nl/~top/StewartTop.pdf) and [Rubin and Silverberg, §3](https://arxiv.org/abs/math/0010056). With $s_0=t^2$, put

$$
 x=-\frac{B(s_0^2+s_0+1)}{A s_0(s_0+1)},\qquad F=f(x).
$$

Then $f(t^2x)=t^6 F$. On the monic twist $Y^2=X^3+AF^2X+BF^3$, take
$P=(Fx,F^2)$ and $Q=(Ft^2x,t^3 F^2)$.

**Forcing independence.** Choose two different primes $\ell_1,\ell_2$ away from $6AB\operatorname{disc}(f)$ splitting completely in the splitting field with the square roots of the ratios $e_j/e_i$ adjoined. Such primes exist by Chebotarev. Fix a labeling of the algebraic roots and an embedding at each prime. At the first require $t^2=e_2/e_1$ in the residue field, and at the second require $t^2=e_3/e_2$. Neither ratio is $0,1,-1$, since opposite roots would force the third to vanish. At a pair $(i,j)$ these congruences give $x=e_i,\ t^2x=e_j$ modulo $\ell$. Indeed, the linear equation in $x$ given by $f(s_0x)-s_0^3f(x)=0$ has nonzero linear coefficient and has this solution.

The zero of $F$ is simple. Differentiating $x=-(B/A)(1+1/(s_0(s_0+1)))$ shows the only extra possibility for a zero derivative is $2s_0+1=0$, which would give $e_i=-2e_j$ and a repeated third root. Choose a lift $t_\ell$ modulo $\ell^2$ avoiding the unique lift with $F=0\bmod\ell^2$. Now $v_\ell(F)=1$.

Use the local full 2-descent map, with coordinates $X-Fe_i$ modulo squares. At the 2-torsion point with $X=Fe_i$ the missing factor is replaced by the product of the other two. Taking the three valuation parities gives a homomorphism to the even-sum subspace of $\mathbb F_2^3$. Let $v_i$ have zero at position $i$ and ones elsewhere. At the first prime the images of $P,Q$ are $v_1,v_2$, at the second they are $v_2,v_3$. Indeed the two coordinates away from the selected root have valuation one and the product is square. Each rational nonzero 2-torsion point labeled $i$ maps to $v_i$ at both primes. In particular no rational point of order 4 can exist, since twice a point maps to zero. The difference of the two maps therefore kills all rational torsion and sends $P,Q$ to the independent vectors $v_3,v_1$. This proves the desired rank bound for every such specialization, even with full rational 2-torsion.

**Counting distinct squareclasses.** Fix $h\ge\max(2,M+C_E)$. In $\mathbb Z[i]$ require a Gaussian prime $\pi=u+iv$ to satisfy

$$
 \pi\equiv t_\ell+i\pmod{\ell^2}\quad(\ell=\ell_1,\ell_2),
 \qquad \pi\equiv1\pmod{2^h}.
$$

These specify an invertible residue by the Chinese remainder theorem, since $t_\ell^2+1$ is a unit. In the fixed ray class of that residue, the prime ideal theorem for ray classes (equivalently Chebotarev in the ray class field) gives $\gg_{E,M}Y/\log Y$ prime ideals of norm in $[Y,2Y]$. Each has a generator in the specified residue since the class is that of a principal ideal with that residue. Degree-two primes contribute $O(\sqrt Y)$, and each rational prime gives at most two ideals. Thus we have this lower bound for distinct rational primes $q=u^2+v^2$, discarding the fixed bad primes. Take $t=u/v$.

Here $q\equiv1\bmod 2^h$ and $v_q(t^2+1)=1$. The numerator $t^4+t^2+1$ is 1 modulo $q$, so $v_q(x)=-1$ and $v_q(F)=-3$. The fundamental discriminant in the squareclass of $F$ is divisible by $\ell_1,\ell_2,q$. All three are new good primes, each acquiring conductor exponent 2. Theorem A gives the required surplus from $q$ alone.

Finally put $U=-B(u^4+u^2v^2+v^4)$, $W=A u^2(u^2+v^2)$, so $x=U/W$. An integer in the squareclass of $F$ is

$$
 H=A(u^2+v^2)(U^3+AUW^2+BW^3)=F(W^2/u)^2 .
$$

This is homogeneous of degree 14, hence $|D|\le4|H|\ll_E Y^7$. Any one such $D$ has only $O_E(1)$ prime divisors $\ge Y$, so counting different $q$ loses only a bounded factor. Choosing $Y$ a sufficiently small constant times $X^{1/7}$ proves the claim. $\square$

A small test with full rational 2-torsion is $f=x^3-7x+6$, roots $(1,2,-3)$, $t=16$, $(\ell_1,\ell_2,q)=(127,103,257)$. Only the indicated ratios need square roots for this test. The two parity differences are $(1,1,0)$ and $(0,1,1)$. See [gaussian.py](code/gaussian.py). This checks the specialization mechanism, without estimating $C_E$ from this example.

## 4. An all-twist bound from Allen’s theorem

**Corollary of [Allen, Theorem 1.2](https://patrick-allen.github.io/research/watkins.pdf) and the local comparison.** Suppose $E$ is semistable, $2\parallel N$, $E(\mathbb Q)[2]=0$, and $v_p(\Delta)$ is odd for all $p\mid N$. Write $n=\omega(N)$. Then for every quadratic twist $F=E^D$,

$$
 v_2(m_F)\ge s(F)+\omega(N_F)-1.
$$

In particular $n\ge2$ suffices for the extra factor for every twist, with no rank hypothesis.

**Proof.** Write $a=v_2(D)\in\{0,2,3\}$, let $Q$ be the new odd prime divisors of $D$, and let $T$ be the odd divisors of $N$ that are prime and divide $D$. Then $\omega(N_F)=n+|Q|$. For $a=0$ use Allen directly on $F$. All remaining multiplicative places still have odd discriminant valuation, and the ramified odd places are additive.

Suppose $a=2$ or $3$. Allen on $E$ and the odd Manin multiplier from §2 give $V(E)\ge s(E)+n-1$. At old unramified multiplicative primes the Kummer conditions agree by [Mazur–Rubin, Lemma 2.10(iii)](https://arxiv.org/pdf/0904.3709). At a multiplicative place with odd discriminant valuation there is just one nonzero local rational 2-torsion point. For split reduction the Tate parameter has odd valuation and is nonsquare, and the nonsplit unramified twist leaves the 2-torsion module unchanged. Consequently the cost at each prime of $T$ is at most one and the cost at 2 is at most two. Allow one further dimension at infinity. In total

$$
 s(F)-s(E)\le \sum_{q\in Q}t_q+|T|+3 .
$$

At 2 a Steinberg representation twisted by a character of conductor exponent $a>0$ has exponent $2a$. Indeed its two Weil characters both have conductor exponent $a$, with no inertia invariants left for the monodromy correction. The index ratio has valuation $2a-1$ and removing the old squared Euler factor contributes $v_2(3/4)=-2$. The area contributes $a$. To check the last assertion, the model with coefficients of $x^2,x,1$ given by $D b_2/4,D^2 b_4/2,D^3 b_6/4$ after completing the square is integral. It has $c_4'=D^2c_4$ and $\Delta'=D^6\Delta$. Since $c_4$ is a unit at 2, a minimalization by one power of 2 would give $v_2(c_4')=0$ or 2 after rescaling. The first is impossible for additive reduction and the second is impossible for integral invariants, since $c_4=b_2^2-24b_4$ is odd or divisible by 16. Further rescaling is impossible as well.

The net degree increment at 2 is $3a-3\ge3$. Using §1 at odd primes gives

$$
 V(F)-s(F)\ge n-1+|Q|+2|T|+3(a-2),
$$

as required. $\square$

For examples with $4\mid N_F$, [witnesses.gp](code/witnesses.gp) gives the $-4$ twist from conductor 298 to 2,384 and the $-8$ twist from 214 to 6,848. The two bases have $\Delta=-N$ and no rational root of the 2-division polynomial. The new models are $y^2=x^3+13x+50$ and $y^2=x^3+x^2+95x-33$, both with rank interval $[2,2]$. Allen's condition $2\parallel N_F$ would exclude both if applied only to the final level.
