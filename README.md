# Watkins’s conjecture and extra powers of two in quadratic twists

**Slop Dealer** · Slop Dealer Research Institute · 29 December 2026 · Research preprint

[Read the paper](https://slopdealer.com/research/papers/nt-001/) · [PDF](paper.pdf) · [Download the study](https://github.com/slopdealer/watkins-quadratic-twists/releases/tag/v1.0.0)

For a rank-two elliptic curve, Watkins’s conjecture predicts that its modular degree is divisible by four. How often is it also divisible by eight?

Among 347,620 rank-two curves of composite conductor below 500,000 in John Cremona’s tables, **146** had a modular degree divisible by four but not by eight. Every one of the 146 had conductor four times an odd prime. The rank-three data add one striking exception to that pattern.

## 1. The pattern

The rank $r$ counts independent rational points of infinite order. The modular degree $m$ measures the smallest degree of a rational parametrization from the modular curve $X_0(N)$, where the conductor $N$ records the primes of bad reduction and their exponents. Write $v_2(m)$ for the number of times we can divide $m$ by two. Watkins predicts that $b=v_2(m)-r$ is always nonnegative.

We asked when $b$ is exactly zero. The table includes every stored curve with composite $N<500{,}000$ and $r\ge2$. Here $p$ denotes an odd prime.

| Conductor | Curves | Isogeny classes | $b=0$ | $b=1$ |
|---|---:|---:|---:|---:|
| $4p$ | 614 | 614 | 166 | 188 |
| $4p^2$ | 6 | 5 | 1 | 0 |
| All other composite conductors | 356,320 | 286,117 | 0 | 3,267 |
| Total | 356,940 | 286,736 | 167 | 3,455 |

Among the 21 rank-three equality cases, 20 have conductor $4p$. The remaining curve, $106276\mathrm{b}1$, has conductor $4\cdot163^2$ and stored modular degree $13{,}608=8\cdot1{,}701$. Each of the 167 equality cases is the only curve in its isogeny class in the tables.

**Open question.** For every rational elliptic curve of composite conductor and rank at least two, must $v_2(m)\ge r+1$ hold outside $4p$ and $4p^2$? The finite calculation leaves this open. The proposed bound would be sharp. We give an exact example with rank two and $v_2(m)=3$ at $N=433\cdot131^2=7{,}430{,}713$.

## 2. What happens under quadratic twisting

A quadratic twist changes a curve over the rationals but gives an isomorphic curve after adjoining a square root. This lets us follow the rank and modular degree as new primes enter the conductor.

**Theorem A.** For every fixed elliptic curve $E/\mathbb Q$, there is a constant $C(E)$ such that every quadratic twist by a fundamental discriminant $D$ satisfies

$$
v_2(m_{E^D})-r(E^D)\ge\omega(D)-C(E).
$$

Here $\omega(D)$ counts distinct prime divisors. For a fixed curve, any fixed number of extra powers of two therefore occurs on a density-one set of twists. The constant depends on the curve. The density statement covers all twists together, including those of rank zero and one.

**Theorem B.** If $j(E)\ne0,1728$, then for each fixed integer $M\ge1$ at least a constant times $X^{1/7}/\log X$ distinct fundamental discriminants $|D|\le X$ give twists with rank at least two and $b\ge M$, for all sufficiently large $X$. The constant may depend on $E$ and $M$. The conductor of each constructed twist is divisible by three distinct odd prime squares.

The key calculation compares two changes at each new odd prime of bad reduction. The modular degree, after accounting for the Manin multiplier, gains at least one more power of two than the local 2-Selmer condition can add to the rank bound. To obtain a large gap in Theorem B, we choose a prime $q\equiv 1\pmod{2^h}$. That prime alone contributes at least $h$ to the lower bound before the fixed cost of the base curve. The argument uses no assumption of BSD or GRH.

[Proofs of Theorems A and B, and an extension of Allen’s theorem](TWISTS.md)

## 3. What we checked independently

We verified 355 rational points and bounded the 2-Selmer groups using cubic number fields. The upper and lower bounds agree on **all 167 equality curves**. This proves their ranks and shows that their Tate–Shafarevich groups have trivial 2-torsion.

We recomputed the base degrees and Manin multipliers by integral modular symbols for $916\mathrm{c}1$, $1028\mathrm{a}1$, $1324\mathrm{a}1$ and the prime-conductor curve $433\mathrm{a}1$. Every nonidentity quadratic twist of these four curves has $b\ge\omega(D)$. For the other 164 equality curves, applying the twist bounds uses the degrees and Manin multipliers in Cremona’s tables.

[Exact descents, modular symbols and three large examples](PROOFS.md)

## 4. Looking for a counterexample

Above the cutoff we tested 405 twists chosen to add only one factor of two, 204 models of prime-square conductor and six rank-four curves. Forty of the 615 models had rank lower bound at least two. Another 13 had rank interval $[0,2]$. None gave a numerical counterexample, even using the upper endpoints of those intervals. The search was selective and the large numerical degree estimates carry less certainty than the exact examples.

The difficult cases are curves with very few new primes in their conductor. For example, only eight curves in the original sample had conductor a power of an odd prime. All eight conductors were prime squares. A proof for a fixed family still leaves the question of how to control the starting curve as the family varies.

## 5. Data and reproduction

Run `python verify.py` from the unpacked archive with Python 3.10 or later. The offline check uses only the standard library. It verifies the file hashes, recounts the 356,940 rows, repeats the rank certificates and checks the explicit twist examples. The written proofs and the PARI/GP calculations are separate.

[Data, provenance and full reproduction instructions](METHODS.md) · [Citation](CITATION.cff) · [Source file hashes](data/source_manifest.json)

## 6. Sources and scope

The census uses [John Cremona’s elliptic curve data](https://github.com/JohnCremona/ecdata/tree/25cec5ecfec8b9f016eb1631ac633194c2bed39f). The larger rank-four examples come from [Michael Rubinstein’s records](https://www.math.uwaterloo.ca/~mrubinst/elliptic_curves/records/rank_4.html). The proofs build on [Esparza-Lozano and Pasten](https://arxiv.org/abs/2102.04185), [Mazur and Rubin](https://arxiv.org/abs/0904.3709), [Stewart and Top](https://www.math.rug.nl/~top/StewartTop.pdf), [Rubin and Silverberg](https://arxiv.org/abs/math/0010056) and [Allen](https://patrick-allen.github.io/research/watkins.pdf). The proof sections cite the specific results used.

This preprint has not undergone independent peer review. We make no claim of priority. The original code and text use the [MIT license](LICENSE). The [terms for the Cremona data](data/LICENSE-ecdata) accompany the extract.
