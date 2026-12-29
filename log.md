# Work record · 29 December 2026

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex with parallel AI assistance selected this problem, derived the bounds, wrote the materials and performed the checks. No independent human mathematical verification is claimed.

## Starting point

[The question](https://github.com/OpenRSI-Foundation/physics-commons/issues/10817) concerns equal ancillary dimensions, a fixed two-qubit generator and arbitrary joint readout. [Pál et al.](https://arxiv.org/abs/2002.12409) give the benchmark and conjecture. [Yu's submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/13538) supplies the coherence and population parameters, a sharp result without cross-sector terms, a universal upper bound with excess at most $(4+o(1))d^{-3/2}$ and unequal-dimension counterexamples to a more general statement. The [pinned proof](https://github.com/hmyuuu/OP/blob/3c973c9331b546a817bc00a9f99c5f87e40a71b4/problems/pc-091335-ppt-maximal-qfi/proof.md) was used to check the scope and the baseline formula.

## Development and controls

* Looking only at the total trace norm of the even coherence reproduces the earlier obstruction. Applying the two partial-transpose estimates before tracing out the ancillary indices gives more information about the singular values. A product-basis average controls their lower tail. A second estimate controls the upper tail of the odd block.
* A Hermitian contraction on the factor space gives the finite improvement. Weighting its entries by the larger endpoint weight gives the asymptotic improvement. Removing one diagonal block and using a regularized trace estimate gives a separate sufficient condition for the conjectured inequality.
* Independent AI checks rederived the loss, constants, singular cases and entry weighting. We made the common zero-column choice explicit for deficient rank. A separate check tested the trace rearrangement and its consequence on 600 matrices. The examples include singular weights and contractions with a largest squared singular value at the boundary.
* The numerical checks compare the ordered-pair formula with the variational expression. The tilted product mixture has nonzero cross-sector terms, positive coherence slack within the region of Section 6, and the older scalar estimate alone exceeds the benchmark. A separate negative control using a Bell pair failed the PPT test as intended. Three entries affected by double rounding in the initial table were replaced by values rounded directly from the high-precision calculation.
* The numerical examples are checks on the derivation. No search over them establishes a global optimum. See the [proof](proof.md) for all generic bounds and the [selected technical events](trace/steps.json) for input and output excerpts.

## Remaining question

For a strict violation, both the coherence slack and the weight imbalance must be positive and the state must lie outside the region of Section 6. The proof bounds the two spectral tails separately. A joint constraint using the cross-sector blocks themselves might close the residual window. Neither a violation nor a proof of the full conjecture has been obtained.
