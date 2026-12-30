# Counting the lost classes and the fixed tensors together

A proposed approach to [the stronger rank bound](ORDINARY.md) compares 2-Selmer classes with classes in the symmetric square. The estimate below controls both the classes lost in that comparison and the fixed tensors. It applies to both transitive subgroups of $\mathrm{GL}_2(\mathbb F_2)$. [CocycleBound.lean](lean/CocycleBound.lean) proves the simultaneous cardinality inequality from the cochain hypotheses below.

Let $E/\mathbb Q$ have no rational two-torsion. Put $V=E[2]$, $D_j=\operatorname{Sym}^2(E[2^j])$, $G=G_\mathbb Q$, $j\ge 1$. The natural homomorphism $\iota:V\to D_j$ is squaring into $\operatorname{Sym}^2 V$ followed by multiplication by $2^{j-1}$ on arbitrary lifts. The pure coefficients of its value are killed by two and the mixed coefficient vanishes. Let $S$ be any finite subgroup of $H^1(G,V)$ and $H$ any finite subgroup of $H^1(G,D_j)$ containing its image. Then

$$
          |S|\cdot |D_j^G|\ \le\ 2^{1+\eta}|H|,\qquad
          \eta=[i\in\mathbb Q(V)],\qquad i^2=-1.                 \tag{1}
$$

There is no absolute irreducibility assumption. In the cyclic case $\eta=0$.

## Two elements suffice

The finite image on $E[2^j]$ contains an element of order three by Cauchy's theorem. The reduction kernel is a 2-group, so this element remains of order three on $V$. Choose a preimage $\tau$ in $G$. There is no assertion that $\tau$ has order three in $G$. For a primitive vector $X$, the pair $(X,Y=\tau X)$ is a basis, since $\tau$ has no residual eigenline. As $\tau-1$ is invertible, $\tau Y=-X-Y$. This argument works at each finite level without a compatible choice as $j$ varies.

Choose $g$ acting trivially on $V$ whose determinant is $1+2^{1+\eta}$ modulo $2^{2+\eta}$ on the Tate module. This is possible by the Weil pairing. The intersection of the division field with the eighth cyclotomic field is abelian of degree at most two. If it contains $i$ it is precisely $\mathbb Q(i)$, which the automorphism $5\bmod8$ fixes. Otherwise use just the fourth cyclotomic field. Use an integral lift of the chosen basis to compute $g$.

Represent every $x\in S$ by the unique cocycle $c_x$ vanishing at $\tau$. The correction is unique because $\tau-1$ on $V$ is invertible. Thus $C_x=\iota c_x$ are pairwise distinct as functions. Write $\delta w(h)=hw-w$ on $D_j$. For every class in the image of $S$, choose a base representative $y$ in $S$. If $x$ maps to that class, the equation

$$
                           \delta w=C_x-C_y                         \tag{2}
$$

has exactly $|D_j^G|$ solutions. The solution sets for distinct $x$ over this class are disjoint. This is the injection proved by the Lean theorem `simultaneous` for arbitrary cochain sets.

Evaluating (2) at $\tau$ forces $w=z(X^2+XY+Y^2)$, by comparing the two pure coefficients. Write

$$
    g=\begin{pmatrix}a&b\\c&d\end{pmatrix},\quad
    P=a^2+ab+b^2-1,\quad Q=d^2+cd+c^2-1,\quad
    M=2ac+ad+bc+2bd-1 .
$$

Evaluating at $g$ gives $2Pz=2Qz=Mz=0\bmod 2^j$. For $\eta=0$, $M\equiv\det(g)-1=2\bmod4$. For $\eta=1$, at least one of $2P,2Q,M$ is nonzero modulo eight. Indeed if $P,Q$ both vanish modulo four then $4\mid b,c$ by oddness of $a,d$ and evenness of $b,c$. Thus $M\equiv\det(g)-1=4\bmod8$. In both cases $2^{1+\eta}z=0$. There are at most $2^{1+\eta}$ such $z$ in $\mathbb Z/2^j$. Counting (2) proves (1).

## Formal scope

The Lean theorem `Watkins.CocycleBound.selmer` handles arbitrary $j$ and arbitrary index type $G$. It takes an additive coboundary operator with the two displayed evaluations, an injective set of normalized cochains with the square constraint at $g$, and a map to a finite type whose equal values give coboundaries. It constructs the injection, proves the order-three fixed line, proves the integer divisibility and cancellation, and bounds the number of coefficient values. It does not formalize Galois representations, the choice of the two elements, global duality or any modularity assertion.
