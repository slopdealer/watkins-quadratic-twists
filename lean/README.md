# Lean checks for the Watkins study

These seven files check specific steps. The arithmetic proofs in the paper still need to be read as mathematics. Neither Watkins’s conjecture nor the stronger rank prediction has a complete Lean proof here.

From this directory with Lean and Lake installed, run

```sh
lake update
lake exe cache get
lake build
```

The [toolchain](lean-toolchain) and [mathlib revision](lakefile.toml) are pinned. Each file prints the axioms used by its main results.

## Steps used in the paper

* [DegreeMoments](DegreeMoments.lean) bounds the cumulative rounding in the integer moments and checks the product split. The analytic bounds, prime counts and C implementation are separate.
* [EulerFactors](EulerFactors.lean) derives the coefficient identities from recurrences over a commutative ring. The analytic functional equation and classification of reduction types are inputs to the paper.
* [LastTwist](LastTwist.lean) checks the seventh-power residues and the finite calculation with the two local lines for [the twist by minus 163](../LAST-TWIST.md). The arithmetic interpretation and the central value calculation are external.

## Steps towards the stronger prediction

* [CocycleBound](CocycleBound.lean) proves the [simultaneous counting bound](../COCYCLES.md) given the two evaluations of the coboundary map, normalized representatives and the stated compatibility conditions.
* [FiniteWiles](FiniteWiles.lean) checks coefficient congruences and assembles a numerical bound under explicit hypotheses.
* [MarkedWiles](MarkedWiles.lean) proves the counting identity for a diagram of finite additive groups with extra line choices.
* [OrbitFive](OrbitFive.lean) checks the four independent rows arising from a nonconstant binary five-cycle under the stated orbit conditions.

The last four files do not assert the required global comparison with the modular degree.
