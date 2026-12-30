# A stronger rank bound tested on 136,730 curves

A rank-two curve of conductor 2,541 illustrates the difference between two predictions. Watkins asks for divisibility by four. The local calculation below asks for 32. Cremona’s entry for `2541c1` gives $m=288=32\cdot9$.

We tested this stronger prediction on the following part of the original census. We kept curves whose Galois group on the nonzero points of order two is $S_3$ and which have good ordinary or multiplicative reduction at two, either directly or after removing a quadratic twist at two. The table uses the published ranks and modular degrees in [Cremona’s data](https://github.com/JohnCremona/ecdata/tree/25cec5ecfec8b9f016eb1631ac633194c2bed39f). Each row counts curves. A direct case already has the desired reduction at two. A match means equality in the **stronger** bound below.

| Action on 2-torsion at two | Curves | Direct | Matches |
|---|---:|---:|---:|
| Ramified | 103,837 | 93,344 | 32,215 |
| Unramified and nontrivial | 22,223 | 19,935 | 6,808 |
| Trivial, real quadratic subfield | 2,855 | 2,686 | 407 |
| Trivial, imaginary quadratic subfield | 7,815 | 7,083 | 2,055 |
| Total | 136,730 | 123,048 | 41,485 |

All 136,730 sampled curves satisfy the proposed inequality. They form a subset of the original census.

## Reproducing the prediction

The [checker](code/ordinary.py) evaluates

$$
 v_2(m)-r\ge\omega(N)-1+B_2+B_{\rm odd}+A-\delta.
$$

Here $\omega(N)$ counts the distinct prime divisors of the conductor. We give the rules to make the prediction testable. The calculation builds on the deformation approach of [Patrick Allen](https://patrick-allen.github.io/research/watkins.pdf). His Theorem 1.2 has more restrictive hypotheses.

For $B_2$ let $h$ be the valuation of the minimal discriminant at two on the ordinary or multiplicative model.

* Direct good reduction gives zero. Direct multiplicative reduction gives $v_2(h)$, reduced by one if $h$ is even and the reduction is nonsplit.
* For a twist back to the sampled curve by discriminant $-4,8$ or $-8$, put $a=2,3,3$ respectively. Take $3a-2$ at a good source and $3a-4+v_2(h)$ at a multiplicative source.

Use the sampled equation with minimal discriminant $\Delta$ at odd primes. For $B_{\rm odd}$ sum over odd multiplicative primes with even $l=v_p(\Delta)$. Put $e=v_2(l)$, $f=v_2(p-1)$ and let $k$ be the largest integer from $0$ to $\min(e,f)$ for which $(\Delta/p^l)c_4^{-3}$ is a $2^k$-th power modulo $p$. Add $e+k-1$, plus one if the reduction is split and $k<f$.

For $A$ sum over additive $p\ge5$. At potentially multiplicative primes add $v_2(p^2-1)-1$. Otherwise put $n=12/\gcd(12,v_p(\Delta))$. If $n=3,4,6$ add $v_2(p-\sigma)-1$ with $\sigma=\pm1$ congruent to $p$ modulo $n$. All other terms are zero. Deduct $\delta=1$ if $A>0$, $-\Delta$ is a square and the case is outside direct good reduction. Otherwise $\delta=0$.

Run `python code/ordinary.py` to retrieve the 50 curve files, verify their hashes and reproduce [the totals](data/ordinary.json). The program joins their minimal models to the compressed census by label.

## What remains open

The [cochain argument](COCYCLES.md) controls one possible loss in a proposed proof. To prove the prediction one would still need the local estimates and an integral comparison between the deformation calculation and the modular degree in the claimed generality. None of the results on the 167 curves or the six rank-four families depends on this prediction.
