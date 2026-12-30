# An exact descent on the 167 equality models and their twists

The notation $D,d,V,s,b,g_q,t_q$ and the local degree calculation are in [TWISTS.md](TWISTS.md). Sections 1 and 2 use integer and rational arithmetic. The modular degree enters separately in §3.

## 1. Descent and the role of the real component

For each of the 167 models in [cubics.json](data/cubics.json) we have $E:y^2=f(x)$ with $f=x^3+a_2x^2+a_4x+a_6$ monic irreducible. Write $\theta$ for a root, $K=\mathbb Q(\theta)$, and $\delta=\operatorname{disc}(f)=\Delta_E/16$. For 166 curves $\delta=\pm p$ for an odd prime $p$. For $106276\mathrm b1$ we have

$$
 f=x^3-x^2-54x+169,\qquad \delta=163^2 .
$$

In all cases $\mathcal O_K=\mathbb Z[\theta]$. This follows by the discriminant-index identity, since an index greater than one in the last case would give field discriminant 1, impossible by Minkowski. In particular there is no rational 2-torsion. The 166 curves with prime absolute discriminant have $S_3$ splitting field and the last has cyclic cubic splitting field.

For any nonzero squarefree $d$ the monic twist has cubic $d^3 f(X/d)$. Standard 2-descent identifies $H^1(\mathbb Q,E^d[2])$ with the kernel of the norm on $K^\times/K^{\times2}$ to $\mathbb Q^\times/\mathbb Q^{\times2}$. Indeed $E^d[2]$ is the kernel of the product on the three copies of $\mu_2$ permuted by the roots, split off by the diagonal as the degree is odd. The Kummer image of a point is represented by $X-d\theta$. The same description holds locally using the product of the completions. One can always use an affine local point away from 2-torsion to represent a local Kummer class, since the coset of doubles is open and infinite. Thus the following bounds apply to the **entire 2-Selmer group**. For background see [Li, *2-Selmer groups, 2-class groups and rational points on elliptic curves*](https://www.math.columbia.edu/~chaoli/EC4d.pdf) and [Yoo and Yu, *Bounds for 2-Selmer ranks in terms of seminarrow class groups*](https://arxiv.org/abs/2005.00194).

At every finite rational prime $l\nmid d$, each valuation of the class above $l$ is even.

* If the local $X$ has negative valuation, the leading term in the monic cubic shows $3v_l(X)$ even and hence $v_l(X)$ even. This gives even valuation at every prime ideal above $l$.
* Otherwise a prime ideal dividing $X-d\theta$ must have $\theta$ reducing to $X/d$ modulo $l$. Monogenicity makes this at most one prime ideal, of residue degree one, even at a ramified prime. The norm is a square so its valuation is even.

At $l\mid d$ let $h_l$ be the number of prime ideals above $l$. The parity vector contributes at most $h_l-1$ dimensions, since its dot product with the residue degrees is zero. Some residue degree is odd since $\sum e_i f_i=3$. At an odd good prime this cost equals $t_l$ as an upper bound, by the splitting types $3$, $1+2$, $1+1+1$. At $p=|\delta|$ of prime discriminant there are two primes above $p$ and the cost is one. At 163 in the cyclic case ramification is total and it costs zero. At 2 the cubic is separable modulo 2 with at most one linear factor, hence the cost is at most one if $d$ is even.

The kernel of all valuation parities with square norm has dimension at most
$\rho+u$, where $\rho=\dim_{\mathbb F_2}\mathrm{Cl}(K)/2$ and $u=1$ for $\delta<0$, $u=2$ for $\delta>0$. Indeed $(\alpha)=\mathfrak a^2$ gives a class in $\mathrm{Cl}(K)[2]$, and the kernel of that map consists of units modulo squares with positive norm. Dirichlet's unit theorem and the norm of $-1$ give the indicated unit contribution. For a real cubic, order the roots of the twisted cubic increasingly. The allowed signs are $(+++)$ and $(+--)$, a subspace of dimension one in the two-dimensional even-sign subspace.

There are two useful refinements.

1. For the cyclic cubic, $3-\theta$ has norm 25 and all valuations even by the same prime-ideal argument. It has one positive and two negative conjugates, since $f(3)=25$, $f(4)=1$ and $f(5)=-1$ with positive leading coefficient. Its cyclic conjugates span the even-sign subspace. For either sign of $d$ at least one of those classes is forbidden. Subtract one from the kernel bound.
2. For each of the 85 other totally real cubics a supplied base point on the compact component gives a class in the kernel with signs $(+--)$ in the original root order. When $d<0$ the root order reverses, so this class is forbidden. Subtract one in this case too. This loss is imposed on the kernel, so it remains valid even when new prime-ideal parities are allowed.

## 2. Replaying the finite proof

Run `python code/ranks.py` without optimization, using [ranks.py](code/ranks.py), [cubic.py](code/cubic.py), [cubics.json](data/cubics.json) and [points.json](data/points.json). No downloaded number field tables, L-values, analytic rank tests or GRH class numbers enter this check.

**Upper bounds.** The checker verifies discriminants, primality and irreducibility modulo at least one prime for each cubic. For four fields a smaller generator speeds the relation search. An explicit polynomial substitution sends the old generator to a root of its cubic in the new algebra. Irreducibility and equality of degrees give an isomorphism, and the discriminants agree.

The Minkowski bound is $(6/27)(4/\pi)^{r_2}\sqrt{|\delta|}$. The code uses a larger integer bound $B$ by $\pi>3$ and rounding upwards. Every prime through the search limit is unramified. Keep a column for each degree-one prime above these primes. This generates the class group, since inert prime ideals are principal and in type $1+2$ the two classes are inverses. Add the relation for the product of all three primes in the fully split case. Search coprime integers $u_0,v_0$ for smooth norms of $u_0-v_0\theta$. For a rational prime $l$ in such a norm, $l\nmid v_0$ and the unique ideal dividing this element corresponds to the root $u_0/v_0\bmod l$. The valuation is exactly the exponent in the norm. Reducing these valid relations modulo 2 gives
$\rho\le\#\text{columns}-\operatorname{rank}_{\mathbb F_2}(\text{relations})$. Early stopping is safe because omitted relations can only decrease this upper bound.

**Lower bounds.** Every rational point is checked directly on its cubic. At good odd primes with a simple linear root, evaluating $X-\theta$ at that root and taking the quadratic character gives a bit on local units modulo squares. Tests with a zero or a denominator divisible by that prime are skipped. The resulting binary matrix has full column rank for the supplied points, proving independence modulo 2. Since $E(\mathbb Q)[2]=0$ this proves the lower rank bound. For positive discriminant the check for a compact-component point compares the point's $x$ to the larger critical point of $f$ by an exact squared inequality.

The calculation gives **355 independent points distributed across 167 curves**, with the largest independence-test prime 43. For each model the rank lower bound equals the Selmer upper bound $\rho_{\mathrm{upper}}+u-\mathbf{1}_{\mathrm{cyclic}}$. Consequently all 146 rank-two and 21 rank-three assertions are exact and $\mathrm{Sha}(E/\mathbb Q)[2]=0$ on each base by the Kummer exact sequence. No finiteness assumption on $\mathrm{Sha}$ is needed. The PARI/GP rank and cover counts recorded alongside the points are cross-checks only.

## 3. What the degree calculation adds

Write $p$ for the unique odd bad prime, $\epsilon=1$ for the cyclic cubic and 0 otherwise, $a=v_2(D)$, and $Q$ for the odd primes dividing $D$ other than $p$. Set $\eta=1$ if $\delta>0$, $\epsilon=0$ and $d<0$, and 0 otherwise. The descent proves

$$
 s(E^D)\le r(E)+\sum_{q\in Q}t_q+
 (1-\epsilon)\mathbf{1}_{p\mid D}+\mathbf{1}_{a=3}-\eta .
$$

For the degree, all these bases have $v_2(\Delta)=4$, conductor exponent 2 at 2, and odd conductor part $p^{1+\epsilon}$. These local facts can also be checked with [local.gp](code/local.gp) by Tate's algorithm. At a simple odd discriminant prime the reduction is multiplicative. The cyclic curve has additive reduction at 163 with discriminant valuation 2. A ramified quadratic twist there gives valuation 8, still additive of conductor exponent 2. Its local norm ratio is 1.

At 2 the base is additive with conductor exponent 2, hence tame. For $a>0$ the character is wild, the twisted conductor exponent is $2a$ and both local Dirichlet series are 1. Indeed wild inertia acts on the twist by that scalar character, so the Swan term is $2(a-1)$ and the fixed subspace is zero. The index ratio contributes $2a-2$. The monic $d$-twist has discriminant valuation 4 for odd $d$ or 10 for even $d$, minimal in either case. Thus the area contributes $\mathbf{1}_{a=3}$. For $a=0$ both contributions vanish. With [the odd-prime formula](TWISTS.md) this gives

$$
 {
 V(E^D)-s(E^D)\ \ge\ V(E)-r(E)
  +\sum_{q\in Q}(g_q-t_q)
  +2(1-\epsilon)\mathbf{1}_{p\mid D}
  +h(a)+\eta,\quad (h(0),h(2),h(3))=(0,2,4).
 }
$$

In particular if $V(E)\ge r(E)$, then $b(E^D)\ge\omega(D)-\epsilon\mathbf{1}_{163\mid D}$. **Every nonidentity twist of each of the 166 prime-discriminant cases gains at least one.** For the cyclic curve the sole nonidentity twist left undecided by this inequality is $D=-163$, which still has conductor $4\cdot163^2$. The [separate calculation](LAST-TWIST.md) gives $s=2$ and $v_2(m)=3$ in that case.

**Which degree inputs are certified?** [witnesses.gp](code/witnesses.gp) computes the Hecke eigenspaces at $2,3,5,7$. Each has dimension two already, so it is the full subspace of the desired newform by modularity and multiplicity one. The integral lattice on this subspace is the pullback from the optimal quotient, since its kernel is connected. The absolute off-diagonal entry of the intersection pairing is the degree, by the pullback formula for cup products. The PARI/GP check also verifies that each rational isogeny class is a singleton and computes the Manin multiplier by the unconditional modular-symbol algorithm. See the PARI documentation for [mspetersson](https://pari.math.u-bordeaux.fr/dochtml/html/Modular_symbols.html#mspetersson) and [ellmaninconstant with flag 0](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellmaninconstant).

| Curve | Weierstrass coefficients | Degree | Manin multiplier | $V$ |
|---|---|---:|---:|---:|
| $433\mathrm a1$ | $[1,0,0,0,1]$ | 28 | 1 | 2 |
| $916\mathrm c1$ | $[0,0,0,-4,1]$ | 132 | 1 | 2 |
| $1028\mathrm a1$ | $[0,1,0,-10,9]$ | 132 | 1 | 2 |
| $1324\mathrm a1$ | $[0,1,0,3,4]$ | 108 | 1 | 2 |

These four computations give the degree and multiplier directly by modular symbols. We now also have [independent enclosures](DEGREE-SUM.md) for all 167 equality bases. With the Manin input in §6, these give $V(E)=r(E)$ throughout. The [46 optimality and Manin files](data/manin.json) provide an additional check.

## 4. A prime-conductor family that attains the proposed bound

For $433\mathrm a1$, $y^2+xy=x^3+1$, $\Delta=-433$. Use $X=4x$, $Y=4(2y+x)$, giving $Y^2=X^3+X^2+64$, and twist this model as in §1. For a root $\theta$ put $\beta=-8/\theta$. Its cubic $g(z)=z^3+z-8$ is irreducible modulo 7 and has discriminant $-4\cdot433$. Dedekind's index criterion at 2 applies to $g\bmod2=z(z+1)^2$ with $g(-1)=-10$ not divisible by 4. Thus $\beta$ generates the ring of integers.

The Minkowski bound is less than 12. At 2 put $U=(2,\beta)$ and $R=(2,\beta+1)$, so $(2)=UR^2$. The element $\beta-2$ has norm $-2$, making $U$ principal. At $3,5,11$ the splitting type is $1+2$. The elements $\beta-1,\beta+1,\beta-3$ have norms $6,10,-22$, respectively, and are divisible by $R$. Hence each degree-one ideal above those primes is in the subgroup generated by $R$. The prime 7 is inert. This gives $\rho\le1$.

At odd primes $\theta$ is a local integral generator because its polynomial has discriminant $-256\cdot433$. For odd $d$, at 2 the reduction $X^2(X+1)$ separates the two primes by the residues of $\theta$. The simple odd root lifts to the unramified degree-one factor, while the ramified factor has residue zero. Both residue degrees are one. As in §1, at most one valuation can be positive for integral $X$, and it must be even. For even $d$ allow one dimension at 2. It follows that

$$
 s(E^D)\le 2+\sum_{q\mid D,\ q\nmid 866}t_q+\mathbf{1}_{433\mid D}+\mathbf{1}_{2\mid d}.
$$

The base points $(-1,1),(0,1)$ are independent by the local tests in [witnesses.py](code/witnesses.py). At 2, $a_2=-1$ for the good base, so $R_2(1/4)=3/2$. For $a>0$ the twisted exponent is $2a$, the index ratio is $3\cdot2^{2a-1}$ and the norm increment has valuation $2a$. The area contribution is nonnegative since the old minimal discriminant is odd. At 433 the ramified increment is at least three. Therefore

$$
 V(E^D)-s(E^D)\ge\omega(D)
$$

for **all** twists, including equality zero at the base.

## 5. Three large-conductor certificates

Here $D$ is odd and coprime to the base conductor, so the exact normalized degree is the base value multiplied by $\prod_{q\mid D}(q-1)((q+1)^2-a_q^2)$. Indeed the area contributes $|D|$, cancelling the odd denominators. [witnesses.py](code/witnesses.py) counts the reductions directly and checks the points and local independence matrices. The Selmer bounds above prove the matching upper ranks.

| Base | $D$ | New conductor | $(q,a_q,t_q)$ | $r=s$ | $m/c^2$ | $V$ |
|---|---:|---:|---|---:|---:|---:|
| $433\mathrm a1$ | $-131$ | 7,430,713 | $(131,-3,0)$ | 2 | 63,390,600 | 3 |
| $1324\mathrm a1$ | $-79$ | 8,263,084 | $(79,-1,0)$ | 2 | 53,905,176 | 3 |
| $916\mathrm c1$ | $-81695$ | 6,113,450,890,900 | $(5,-3,0),(16339,4,2)$ | 3 | 62,187,150,425,444,352 | 12 |

For the first, the minimal equation is $y^2+xy+y=x^3-358x-2250723$. Points $(297,4736),(353,6276)$ become points on the monic twist under $X=4x+44$, $Y=4(2y+x+1)$. The 2-adic Manin multiplier is a unit by [Česnavičius, Theorem 1.2](https://arxiv.org/pdf/1703.02951) and the absence of rational 2-torsion. Thus **$v_2(m)=3=r+1$**. The conductor is $433\cdot131^2$, so a uniform extra two powers outside the proposed exceptions is impossible even above the original cutoff.

For the second, translating $X=x+26$ on the monic twist gives the model in the script. For the third, the rank bound is $2+0+2-1=3$ by the real-component improvement. For these last two the statements needed here are $v_2(m)\ge3$ and $v_2(m)\ge12$, respectively. No general Manin conjecture is needed.

The third example is also $t=2$ in [Theorem B](TWISTS.md), with $F=-16339/512000=-81695/1600^2$. For this particular base the two roots 5 and 19 modulo 53 give independent quadratic-character tests on the two constructed points whenever $t\equiv2\bmod53$. Thus one can also obtain an elementary infinite family with unbounded surplus by imposing $v_q(t^2+1)=1$ at any finite list of additional good primes $q\equiv1\bmod4$ by CRT. Each contributes at least one and appears in the twist squareclass.

## 6. Recovering the actual degrees in §5


There is a way to obtain $m$ itself in all three examples. It needs more than the unit-at-two assertion used above.

**Optimality.** [Mazur's theorem on rational prime isogenies](https://www.math.columbia.edu/~goldfeld/Mazur-Goldfeld1978.pdf#page=2) leaves only the primes up to 19 and $37,43,67,163$. [witnesses.py](code/witnesses.py) checks the following list by direct point counts. For each possible prime $\ell$ at least one listed good prime $p\ne\ell$ has $X^2-a_p X+p$ irreducible modulo $\ell$. This forbids a stable line. The test at $\ell=2$ is odd trace for odd $p$.

| Base | Pairs $(p,a_p)$ sufficient to exclude every prime degree |
|---|---|
| $433\mathrm a1$ | $(2,-1),(3,-2),(5,-4),(7,-3)$ |
| $1324\mathrm a1$ | $(3,-2),(5,-3),(7,-4),(11,-2)$ |
| $916\mathrm c1$ | $(3,-3),(5,-3),(11,-3),(17,-7)$ |

A quadratic twist preserves all stable lines by scalar twisting, including when the twist is ramified at a listed test prime. This applies to the representation globally. A minimal isogeny to a different member of the class would have nontrivial cyclic kernel, by factoring out full multiplication kernels. A prime order subgroup of that kernel would be stable. Thus each twisted curve is optimal.

**Manin multiplier.** We can now apply [Chi, Liu and Nie, Theorem 1.1](https://arxiv.org/abs/2610.25672). Only their special case with no rational two-torsion is required. Here is the short version of the argument in this case, to make the input precise. It uses the unbounded denominators theorem and the congruence argument for isogeny lifts in that paper, also used by [Qiyue Tang, Lemmas 2.1 and 2.2](https://hexagonmath.org/pdf/2611.00285v1). It does not require the last step on Igusa curves in Chi, Liu and Nie.

Let $c>0$ be the multiplier of the based optimal map $\phi$. At every prime $p\mid c$ the curve is additive by [Česnavičius, Theorem 1.2](https://arxiv.org/pdf/1703.02951#page=2). At such a prime the formal logarithm $L$ for a minimal parameter is integral with linear term one. To see this, $[p](T)\in pT\mathbb Z_p[[T]]$ since the smooth additive special fiber is killed by $p$. In $pL(T)=L([p]T)$, comparing the coefficient of $T^n$ for $n>1$ gives $p(1-p^{n-1})L_n$ divisible by $p$ if all earlier coefficients are integral. The compositional inverse is integral too. The coefficient $a_{pn}$ vanishes for every $n$. Consequently the analytic lift $\psi$ through $[c]$ starting at $O$ has integral expansion at $p$ since its logarithm is $\sum a_n q^n/n$. At other primes use the integral expansion of $\phi$ on the smooth Tate neighborhood of the cusp (Néron mapping property) and the integral inverse of $[c]$. Its lifted parameter is therefore $q+O(q^2)$ with coefficients in $\mathbb Z$, up to choice of sign.

We spell out the monodromy argument. The map on the upper half-plane changes by constant translations in $E[c]$ under $\Gamma_0(N)$. Its stabilizer has finite index and contains every parabolic since the covering $[c]$ is étale over the value at each cusp. The meromorphic functions $x(\psi),y(\psi)$ have integral Laurent expansions by the leading unit just proved. Their interior poles can be cleared by a common polynomial in $j$ with integer coefficients. Indeed they lie above points of $\phi^{-1}(O)$, an algebraic finite set. Multiply further by a high power of the modular discriminant to clear poles at all cusps. Apply [Calegari, Dimitrov and Tang, Theorem 1.0.1](https://arxiv.org/pdf/2109.09040#page=2) to the two resulting holomorphic forms. Hence the stabilizer contains a principal congruence subgroup, say modulo a multiple $L$ of $N$.

It also contains $\Gamma_1(N)$. Modulo each prime power dividing $L$ we have all upper unipotents and all lower unipotents with parameter in $(N)$, using the two parabolic subgroups at infinity and zero. These choices can be made independently by the Chinese remainder theorem. Where $N$ is a unit they generate the special linear group. Else a matrix in $\Gamma_1(N)$ has upper-left entry $u\equiv1\bmod N$ a unit, so eliminate its off-diagonals. With $U,V$ denoting upper and lower unipotents the remaining diagonal equals

$$
       \operatorname{diag}(u,u^{-1})
            =U(1)V(u-1)U(-u^{-1})V(-u(u-1)).
$$

Thus the lift is a map on $X_1(N)$ and the diamond translations are rational. Indeed it is a lift of an algebraic map through a finite étale isogeny, so is defined over $\overline{\mathbb Q}$ by the connected components of the pullback. Each Galois conjugate differs by a constant in $E[c]$. Taking the difference under any diamond, defined over $\mathbb Q$, removes that constant. Optimality makes the translations exhaust $E[c]$, since connected kernel on the Jacobian gives surjectivity on integral homology. The Weil pairing now gives $c\mid2$, and $E(\mathbb Q)[2]=0$ gives $c=1$.

Hence all three values printed as $m/c^2$ in §5 are the actual modular degrees with this additional argument. In particular the second example also gives **exact** gap one. The first valuation follows already from §5.
