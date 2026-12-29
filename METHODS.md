# Checking the Watkins calculations

## Offline verification

Extract the release ZIP and run this command from its top directory with Python 3.10 or later, with assertions enabled.

```sh
python verify.py
```

The verifier uses the standard library. It checks the SHA-256 manifest, reads the compressed census, counts the equality curves and matches their models to the algebraic certificates. It rebuilds the binary matrices of cubic ideal relations, verifies all 355 points, checks the three explicit twists and repeats the local specialization example. It recounts the numerical searches from their recorded inputs and outputs. It cannot verify a written proof, establish database completeness or certify a numerical modular degree.

## Where the data came from

We joined curve and modular degree files from [John Cremona’s ecdata](https://github.com/JohnCremona/ecdata/tree/25cec5ecfec8b9f016eb1631ac633194c2bed39f) at commit `25cec5ecfec8b9f016eb1631ac633194c2bed39f`. Each of the 50 conductor intervals has two files. The joins compare the identifiers and all five Weierstrass coefficients on all 3,064,705 input rows. We kept every row with composite conductor below 500,000 and stored rank at least two, including every curve in each selected isogeny class.

The [compressed CSV](data/certificate.csv.gz) contains the identifying fields, rank, torsion order, modular degree, its 2-adic valuation and the difference between the valuation and rank. The uncompressed SHA-256 is `7cbf0c83ee784661ca008f9046de3240abd65afa51f01c8dbb9948ff7df584e0`. The [100 source hashes](data/source_manifest.json) and the [46 optimality file hashes](data/manin.json) are separate. The derived extract and source fields from Cremona’s tables remain under the [Artistic License 2.0](data/LICENSE-ecdata). We added the valuations, selection and derived counts. No endorsement by the database authors is implied.

To regenerate the rows from the pinned source, run the following in order. Downloads are cached in `.cache` or the folder named by `WATKINS_CACHE`. The first command compares the regenerated CSV to the distributed one byte for byte. Use a working copy for recalculations as the later commands write results.

```sh
python code/rebuild.py
python code/sample.py
python code/cubic.py
python code/manin.py
```

## PARI/GP calculations

Set `GP` to the path of the GP executable if it is outside your search path. The following shell commands use PARI/GP 2.19.1. The first command includes the unconditional modular-symbol calculations for the four small bases. The second and third reproduce the point search with the default cache location. Different versions may find different bases of rational points.

```sh
GP=gp
"$GP" -q -f < code/witnesses.gp
cat .cache/equality.gp code/local.gp | "$GP" -q -f > .cache/points.tmp
python code/ranks.py --collect
```

To repeat the three searches, use the commands below. The prime-square search also needs SymPy. The rank-four command can take several minutes. Omit `--rerun` to continue from saved results.

```sh
python code/inert.py "$GP"
python code/squares.py "$GP"
python code/rank4.py "$GP" --rerun
```

* [One-factor twists](code/inert.py) take the first curve in each class of prime or four-times-prime conductor below 50,000 with positive stored rank, trivial torsion and stored equality. For each, take the first good prime $q\equiv3\bmod4$ with odd trace and $Nq^2>500000$. The screen uses the stored base degree and assumes an odd base Manin multiplier.
* [Prime squares](code/square.py) use bounded searches for integral solutions of $c_4^3-c_6^2=\pm1728p^k$ with $k=2,3,4$, and their complementary twists. For $709\le p\le80000$ the search found 204 models at 101 distinct levels. PARI checks minimality and conductor.
* [Rank four](code/rank4.gp) starts from the first ten entries of [Rubinstein’s records](https://www.math.uwaterloo.ca/~mrubinst/elliptic_curves/records/rank_4.html). Six have composite conductor above 500,000. At conductor 614,066 the numerical normalized degree is 558,688, with valuation 5.

The [PARI manual](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellmoddegree) explains the distinction between the normalized degree $m/c^2$ and $m$. In each numerical search we subtract the upper endpoint of the rank interval. The exact examples use the formula in [the proof](PROOFS.md).

## Data guide

The JSON records use the following column order. A model means $[a_1,a_2,a_3,a_4,a_6]$.

* [Cubic fields](data/cubics.json) give the label, model, rank, degree, elliptic discriminant, rounded Minkowski bound, prime cutoff, number of columns, binary relation rank, upper bound on 2-class rank, search radius and rank upper bound.
* [Points](data/points.json) give the label, local information and points as numerator and denominator pairs for $x$ and $y$. The local fields are $N,p,v_2(\Delta),v_p(\Delta)$, Tamagawa numbers at 2 and $p$, positive-discriminant and compact-component flags, stored rank, GP rank bounds, cover count and stored degree valuation.
* [Twists](data/inert.json) give base conductor, class, model, rank, degree, $q,a_q$, new conductor, rank bounds, compact-component flag ($-1$ for negative discriminant) and estimated gap.
* [Squares](data/squares.json) give $p,k$, model, rank bounds, third GP rank field, numerical normalized degree or zero when skipped, and estimated gap or null.
* [Rank four](data/rank4.json) gives the model, conductor, rank bounds, numerical normalized degree and valuation for each level.
* [Census counts](data/sample.json) include a witness attaining each observed minimum of $b-\omega(N)+1$ by the exponent of 2 in $N$.

For a clean verification after making changes, extract a fresh copy of the published archive. The manifest refers to the released bytes.
