# Isolating modular degrees by interval arithmetic

For $E=[1,-1,0,-34,64]$ we obtain

$$
                 558687.6749 < m_E < 558688.2142.
$$

In particular $m_E=558688=2^5\cdot17459$. This example has conductor $614066=2\cdot307033$ and rank four. It attains the proposed extra factor away from $4p$ and $4p^2$. Its discriminant is $4\cdot307033$, so the residual image at 2 is trivial. It lies outside [Allen's odd-valuation hypotheses](https://patrick-allen.github.io/research/watkins.pdf#page=2). We calculate its degree and rank independently.

The computation uses a bound on **every** neglected coefficient, including prime traces beyond a cutoff smaller than the final summation range. We use the absolute normalization of the Petersson integral, without division by the index. The analytic methods are classical. The implementation uses a positive convolution, short blocks of integer moments, and a shared set of Taylor expansions to make the error test inexpensive.

## 1. Arithmetic inputs

For $f=\sum a_n q^n$ the normalized newform, write $A_E$ for the covolume of the lattice of the Néron differential and $c$ for the positive Manin constant. Integrating along the parametrization gives $m_E/c^2=4\pi^2\|f\|^2/A_E$. All models are checked minimal and of the indicated conductor. For each of our targets the direct good-prime counts in **singleton** exclude every possible prime degree from [Mazur's list](https://www.math.columbia.edu/~goldfeld/Mazur-Goldfeld1978.pdf#page=2). For each candidate $\ell$ we find a good prime $q\ne\ell$ for which the characteristic polynomial $X^2-a_qX+q$ has no root mod $\ell$. This proves optimality as in [PROOFS §6](PROOFS.md). For $614066$ the sufficient pairs $(q,a_q)$ are $(3,-3),(5,-4),(11,-4),(17,-5)$.

For the squarefree levels we use [Česnavičius](https://arxiv.org/abs/1703.02951), which gives $c=1$ unconditionally. For the additive levels we use the prime-to-rational-two-torsion case of [Chi, Liu and Nie](https://arxiv.org/abs/2610.25672) as specified in [PROOFS §6](PROOFS.md). Without this second input those analytic intervals concern $m_E/c^2$. In particular an integer in such an interval cannot be identified with the degree by rounding unless the multiplier is justified.

The [rank-four computation](data/rank4_certified.json) runs PARI **ellrank** from the six models and checks independence on the monic cubic by [quadratic-character evaluations](code/ranks.py). For example the four points at $614066$ are $(-6,8),(-5,12),(-3,13),(19,68)$. All six descents give $[4,4,0]$. The same two checks are used on the [14 prime squares](data/tame_squares.json). The [167 ranks](PROOFS.md) have separate cubic descent proofs. The computed degrees do not use the Mordell–Weil ranks.

## 2. The squarefree formula from a theta function

This is a weight-two specialization of the type of Petersson product formula discussed by [Collins following Nelson](https://arxiv.org/abs/1802.09740). Here is a direct derivation to specify all factors. Put

$$
 H(x)=\int_0^\infty e^{-u-x/u}\,\frac{du}{u}=2K_0(2\sqrt{x}),\qquad
 F(x)=2H(x)+H'(x),\quad W(x)=xF(x).
$$

Then $W(x)=z^2K_0(z)-zK_1(z)$ for $z=2\sqrt x$.

Let $z_0=x_0+iy$ and $Q_{c,d}(z_0)=|c z_0+d|^2/y$. The lattice has covolume one, and its dual is a rotation of it. Hence the theta sum of $\exp(-\pi t Q)$ satisfies $\theta(t)=t^{-1}\theta(1/t)$ by Poisson summation. Differentiating at 1 gives

$$
 1=\sum_{(c,d)\ne(0,0)}(2\pi Q_{c,d}-1)e^{-\pi Q_{c,d}}.
$$

Multiply by $y^2|f|^2$ and integrate with hyperbolic measure. The absolute value sum has at most polynomial growth at cusps and the form decays exponentially. Unfold the primitive rows modulo sign, with common factor $\ell\ge1$. Each cusp contributes a strip of its width $D$ and the row factor $(2\pi\ell^2/y-1)e^{-\pi\ell^2/y}$. The sign gives a factor of two.

For squarefree level there is one cusp per divisor $D$ of $N$ and the Atkin–Lehner operator of determinant $D$ reaches that cusp from infinity. An integral scaling matrix of determinant one followed by $\left(\begin{smallmatrix} D & b\\ 0 & 1 \end{smallmatrix}\right)$ gives this operator. Since $f$ is an eigenform, the squared magnitudes in the cusp expansion in frequencies $n/D$ are $a_n^2/D^2$. Integration in the horizontal coordinate contributes $D$. For each frequency substitute $u=4\pi n y/D$. Thus

$$
 \|f\|^2=\frac{1}{2\pi}\sum_{D\mid N}\sum_{n,\ell\ge1}
 \frac{a_n^2}{n} W(4\pi^2 n\ell^2/D).
$$

Indeed the remaining integral is $\int_0^\infty(2x/u-1)e^{-u-x/u}du=W(x)$ by substituting $x/u$ for $u$ in the second part. Define

$$
 b_k=\sum_{\ell^2\mid k}\ell^2 a_{k/\ell^2}^2,\qquad
 S(D,b)=\frac{4\pi^2}{D}\sum_{k\ge1} b_k F(4\pi^2 k/D).
$$

Our first formula is

$$
               {\frac m{c^2}=\frac{2\pi}{A_E}\sum_{D\mid N}S(D,b).}   \tag{1}
$$

## 3. The primitive formula, including additive primes

In the second method all the examples have squarefree conductor or the following local structure. A prime with exponent two has potentially good tame inertia of order three or six, and all other bad primes have exponent one. For $p\ge5$ this follows from the prime-square conductor and minimal discriminant valuations $2,4$ used here. Potentially multiplicative additive reduction would give valuation greater than six. At 2 the conductor exponent two and additive reduction imply zero Swan conductor. Since tame inertia then has odd order and the automorphism group at good reduction in characteristic two has odd part dividing three, the order is three. See the [local inertia classification](https://jvoight.github.io/articles/inertial-types-042325.pdf).

Set $Q=\operatorname{rad}N$. At each additive prime let $\epsilon_p=1$ for $p\equiv1\bmod3$ and $-1$ otherwise. On the two inertia eigenlines the eigenvalues are inverse and distinct. The only invariant line in the symmetric square is their mixed term. Frobenius either preserves the eigenlines or interchanges them, according as $p$ acts trivially or by inversion on tame inertia. Its mixed eigenvalue is its determinant times $\epsilon_p$, hence $\epsilon_p p$ in arithmetic normalization. The symmetric-square conductor exponent is two. The same exponent holds at multiplicative primes by monodromy, so the conductor of the symmetric square is $Q^2$.

Let $L_2$ denote the motivic symmetric-square function and define nonnegative coefficients $B_k$ by

$$
            \zeta(s)L_2(s+1)=\sum_{k\ge1}\frac{B_k}{k^{s+1}} .
$$

They are multiplicative. At good primes $B_{p^j}=b_{p^j}$ by the two-root identity. In detail, let $x+y=a_p$ and $xy=p$. The sequence $a_{p^j}^2$ has generating function

$$
 \frac{1+pT}{(1-x^2T)(1-y^2T)(1-pT)}.
$$

Dividing by $1-p^2T^2$ leaves the symmetric-square denominator and one further factor $1-pT$ in the denominator. The proof in [EulerFactors.lean](lean/EulerFactors.lean) works even at coincident roots. It also checks the bad-prime recurrence and the sign of $ad+bc$ relative to $ad-bc$ above. This is the mixed coefficient of [GLn's symmetric-square matrix](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Reciprocity/RegularWeight/GaloisRepresentations/TensorAndSymmetricSquare/SymmetricSquareMatrix.lean#L9-L17). The code here is independent of the GLn build. The matrix identity does not supply any comparison of Selmer ranks to modular degrees.

At the other primes the Euler factors give

$$
 B_{p^j}=\begin{cases}
 1+p+\cdots+p^j &p\parallel N,\\
 p^j(1+\epsilon_p+\cdots+\epsilon_p^j)&p^2\parallel N.
 \end{cases}
$$

By [Watkins, equations (1-1) and §2](https://emis.muni.cz/journals/EM/expmath/volumes/11/11.4/pp487_502.pdf#page=2) the degree formula and completed functional equation in this normalization are

$$
 \frac m{c^2}=\frac{N L_2(2)}{2\pi A_E}\prod_{p^2\mid N}(1-\epsilon_p/p),
 \qquad
 \mathcal D(s)=\left(\frac{Q}{4\pi^2}\right)^s\Gamma(s)\Gamma(s+1)
                    \zeta(s)L_2(s+1)=\mathcal D(1-s).
$$

The latter equality follows by multiplying the two completed functions and using gamma duplication. Equivalently, for the degree formula unfold the Eisenstein series at infinity of residue $3/(\pi[\mathrm{SL}_2(\mathbb Z):\Gamma_0(N)])$. The local ratio of $\sum a_n^2/n^{s+1}$ to $\zeta(s)L_2(s+1)/\zeta(2s)$ at a multiplicative prime is $1/(1+p^{-s})$, and at an additive prime it is $(1-\epsilon_p p^{-s})/(1+p^{-s})$. This recovers the displayed factors.

Integrate $(2s-1)\mathcal D(s)$ upwards on $\Re s=3$ with factor $1/(2\pi i)$. Shifting to $-2$ negates the integral and crosses two equal residues, each $Q L_2(2)/(4\pi^2)$. The completed functions have the standard vertical strip bounds and gamma decay. Mellin inversion of $\Gamma(s)\Gamma(s+1)$ gives $-xH'(x)$, and applying $-2x\,d/dx-1$ to it gives $W(x)$ since $xH''+H'=H$. Hence the integral equals $S(Q,B)$, giving the second formula

$$
      {\frac m{c^2}=\frac{2\pi}{A_E}
             \left(\prod_{p^2\mid N}(p-\epsilon_p)\right) S(Q,B).}  \tag{2}
$$

For $4p^2$ with $p=163$, the length parameter is only 326 and the multiplier is $3\cdot162$. For squarefree levels the two formulas are also related by the local identity $B_k=\sum_{d\mid(N,k)}d b_{k/d}$. They share the traces, the period and the Bessel kernel. Agreement tests different coefficient computations and normalizations.

## 4. Controlling the errors

### Period

All interval computations use python-flint Arb at 192 bits. Put $Y=2y+a_1x+a_3$ and $Y^2=4x^3+b_2x^2+2b_4x+b_6$. The differential is $dx/Y$. The three isolated roots of this cubic are computed by Acb. A ball meeting the real line represents a real root if its conjugate is disjoint from all other balls, since conjugation permutes the roots. With three real roots $e_1>e_2>e_3$ put $t=\sqrt{e_1-e_3}$. The complete elliptic integral formula gives

$$
 A_E=\frac{\pi^2}{\operatorname{AGM}(t,\sqrt{e_1-e_2})
                         \operatorname{AGM}(t,\sqrt{e_2-e_3})}.
$$

With only one real root $e$, translating to zero and dividing $Y$ by two gives $y'^2=x'^3+u x'^2+v x'$ with $u=3e+b_2/4$, $v=3e^2+b_2e/2+b_4/2$. The quotient by $(0,0)$ has roots $u\pm2\sqrt v,0$. The map with $X=x'+u+v/x'$ and ordinate $y'(1-v/x'^2)$ pulls the new differential back to the old one. Its degree is two, so we take twice the area for that real-root triple.

### Tail after integer $M$

For both coefficient systems $0\le b_k,B_k\le 8k^2$. For $b_k$ use $|a_n|\le d(n)\sqrt n\le2n$ and $\sum_{\ell\ge1}1/\ell^2<2$. For $B_k$ split off the bad part $a$ of $k$. Its coefficient is at most $a^2$ by the local formulas. At $z=2\sqrt x\ge4\pi$ we have

$$
 |F(x)|\le 4K_0(z)+4K_1(z)/z \le 4e^{-z}.
$$

Indeed the integral $K_\nu(z)=\int_0^\infty e^{-z\cosh t}\cosh(\nu t)dt$ is bounded by $e^{-z}\sqrt{\pi/(2(z-\nu^2))}$ for $\nu=0,1$ by the elementary lower bound for $\cosh t$ and $\cosh t\le e^{t^2/2}$. Thus when $M\ge D$ we bound the absolute tail, before multiplication by $4\pi^2/D$, by

$$
  32\int_M^\infty u^2e^{-4\pi\sqrt{u/D}}du
   =64\left(\frac D{16\pi^2}\right)^3 e^{-z}\,
           (z^5+5z^4+20z^3+60z^2+120z+120),\qquad z=4\pi\sqrt{M/D}.
$$

The integrand is decreasing on this range. The code completes the last block before truncating and uses its actual endpoint.

### Prime traces and sieve

Let $B$ be a prime cutoff with $B^2>M$. Compute every prime trace through $B$ with PARI **ellap** on the supplied model. The [segmented sieve](code/degree_sieve.c) checks the prime indices and Hasse bounds. For the good prime powers it uses the two-step Hecke recurrence, and

$$
                  b_{q^i}=a_{q^i}^2+q^2 b_{q^{i-2}}\quad(i\ge2).
$$

It uses the displayed bad factors of the selected formula. Each omitted prime $q>B$ can occur only to the first power in any $k\le M$ and only one such $q$ can divide $k$. At $k=uq$ the bound for the coefficient is then $4q$ times the computed coefficient at $u$. The primitive calculation takes $B\ge Q$, and in the squarefree cusp calculation the bad prime square of the trace is known to be one. We sum the omitted bounds by block and charge them the upper bound for $|F|$ at or to the left of the first argument. The function $2H-H'$ used for this is decreasing. No independence of the coefficients is assumed.

The integer range checks are for $B,M\le16\,000\,000$. Trace magnitudes fit a signed short and their integer squares fit 32 bits. At a step reaching prime power $q^i\le M$, each term of the signed Hecke recurrence has magnitude at most $4q^i$ by Hasse and $|a_n|\le2n$. The coefficient squares, products of prime-power weights, and truncated missing-prime estimates are bounded by $8M^2$, well within 64 bits. The bound also applies to a partial product by the same estimate on the part already factored. The block sums are checked for overflow before each addition. Sieve primes run only through $\sqrt{M}$, which is at most 4000.

### Positive Taylor coefficients

For a block $i\le k\le j$ put $x_k=4\pi^2 k/D$ and take $X\ge x_j$. Write $r_k=1-x_k/X$. In the direct version $X=x_j$. In the reused grid version $X$ is a dyadic rounding of $j/D$ upwards times $4\pi^2$, with $1-x_j/X\le1/128$. Both have $0\le r_k<1/32$. The series $H(X(1-r))=\sum h_i r^i$ has nonnegative coefficients by the integral representation. With $z=2\sqrt X$, its equation $xH''+H'=H$ gives

$$
 h_0=2K_0(z),\qquad h_1=zK_1(z),\qquad
 h_{j+1}=\frac{Xh_{j-1}+j^2h_j}{j(j+1)}\quad(j\ge1).
$$

The coefficients for $F$ are $2h_j-(j+1)h_{j+1}/X$. Their absolute values are bounded by the coefficients with a plus. For $0\le r\le \rho<1/2$, the tail starting at degree 12 is bounded by

$$
                (2\rho)^{12}(2H(X/2)-H'(X/2)).
$$

This follows termwise by comparison at $r=1/2$. Multiply by the sum of included weights in the block. For the omitted weights the same majorant at $X/2$ without the geometric factor suffices. The grid version composes the degree-11 polynomial with $r_k=(1-\beta)+\beta(1-k/j)$, $\beta=x_j/X$.

### Integer moments

Put $W$ equal to the least power of two at least $j-i+1$. For each term of weight $c_k$ included in the block the sieve starts at $y_0=2^s c_k$ and iterates

$$
            y_{a+1}=\left\lfloor \frac{j-k}{W} y_a\right\rfloor .
$$

The exponent $s\le34$ is chosen so the scaled block mass fits in 63 bits. Each step is nonincreasing. Splitting at the binary point as in **splitProduct** in [DegreeMoments.lean](lean/DegreeMoments.lean) keeps the first product bounded by $y_a$ and the second below $W^2\le2^{36}$. The theorem **rounding** proves

$$
           y_a W^a \le y_0(j-k)^a\le(y_a+a)W^a.
$$

Summing, then scaling by $2^{-s}(W/j)^a$, encloses each moment of $1-k/j$. Single-term blocks have exact zero moments for $a>0$. This is the only rounding done by the integer code.

## 5. Tests independent of the table degrees

The [integer cross-check](code/check_degree.py) uses GP **ellan** and a direct square-divisor convolution. For (2) it applies the Euler correction as a separate divisor sum. At multiplicative primes the additional factor is $1+p^{-s}$, and at additive primes of positive sign it is $1+2\sum_{j\ge1}p^{-js}$. Six ranges total **320,254 coefficients**. Every one of the **33,840 block moments** contains the independently computed integer after undoing its scaling. The missing-prime sums agree as well. The small levels 11 and 1849 also have direct, term-by-term Bessel checks on the finite sums. [Outputs](data/check_degree.json).

| Conductor | Degree | $v_2(m)$ | Lower endpoint rounded down | Upper endpoint rounded up |
|---:|---:|---:|---:|---:|
| 556838 | 270528 | 6 | 270527.866 | 270528.088 |
| 614066 | 558688 | 5 | 558687.674 | 558688.215 |
| 709111 | 807360 | 6 | 807359.383 | 807360.408 |
| 723211 | 244544 | 6 | 244543.704 | 244544.195 |
| 773926 | 4405248 | 11 | 4405247.354 | 4405248.426 |
| 787882 | 966144 | 9 | 966143.654 | 966144.229 |

The table uses (1). At the fourteen prime-square levels of rank at least two in the targeted search, five attain $v_2(m)=r+1$.

| $p$ | $N=p^2$ | Rank | Degree | $v_2(m)$ |
|---:|---:|---:|---:|---:|
| 1259 | 1585081 | 2 | 189000 | 3 |
| 7867 | 61889689 | 2 | 29104200 | 3 |
| 16811 | 282609721 | 2 | 86985288 | 3 |
| 29339 | 860776921 | 2 | 460814040 | 3 |
| 64763 | 4194246169 | 2 | 2455462296 | 3 |

The normalized analytic calculation becomes an exact degree under the inputs in §1 because the entire interval contains a unique integer. The stored endpoints **lower** and **upper** give more digits than the deliberately short Arb display **interval**. The rank-four bound uses no general Manin conjecture, and no degree calculation here uses the BSD formula.

## 6. Equality cases and reproduction

Using (2) on the [167 equality models](data/tame_equality.json) gives 167 one-integer intervals. All 167 recovered degrees match Cremona’s integers and have valuation equal to the independently proved rank. The computation used 17,181,755 prime traces, counted separately for each curve at its final cutoff. The model list was selected using the old data. Neither the coefficient calculation nor the stopping rule takes a candidate degree. This supplies the missing degree premise for the other 164 cases of [PROOFS §3](PROOFS.md#3-what-the-degree-calculation-adds). At $106276\mathrm b1$ the interval is contained in $(13607.99899,13608.00101)$ and the degree is $13608$. The [remaining twist](LAST-TWIST.md) is handled separately.

The [six squarefree examples](data/tame_rank4.json) also give the same six integers by (2) as by (1). The coarser omitted-prime bound for (2) led to larger trace cutoffs. The checker compares the two trace digests against the raw traces and checks the entire shared prefix. It also compares all fourteen [prime-square intervals](data/tame_squares.json) with the values from the earlier search. The [batch output](data/check_degree.json) reports 4,396,871 and 535,011 traces for these respective groups. These counts are from the primitive calculation only.

Run these commands from the unpacked archive with a C compiler, PARI/GP and Python with python-flint. The calculation used GP 2.19.1, Python 3.11 and python-flint 0.9.0. Replace the executable paths as needed. Use a working copy of the data. The scripts compare computed results with existing entries and write checkpoints.

```sh
cc -O2 code/degree_sieve.c -o /tmp/sieve
python code/degree_sum.py /path/to/gp /tmp/sieve --replay
python code/tame_degree.py /path/to/gp /tmp/sieve squares --replay
python code/tame_degree.py /path/to/gp /tmp/sieve equality --replay
python code/tame_degree.py /path/to/gp /tmp/sieve rank4 --replay
python code/check_degree.py /path/to/gp /tmp/sieve
python code/check_degree.py /path/to/gp /tmp/sieve --batch
python code/ranks.py
python code/rank4_twists.py
python code/last_twist.py
```

The cache defaults to .cache/certified_degree under the archive root. Set WATKINS_CACHE to choose another cache root. Omit **--replay** to skip completed entries when resuming. The last three commands use only Python’s standard library. Leave assertions enabled.
