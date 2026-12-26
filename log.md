# Research and checks

## Starting point

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8520) already gave the spherical harmonic coefficients, positive second variation along fixed smooth deformations at one quarter, and a global counterexample at one third. The question asks for a global comparison at one quarter. We checked the [site statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-090951/) and searched public issues by number and subject. The nearby work of Abas on boundary chord means concerns the oscillation of one conditional average. The Riesz liquid drop classification discussed in the proposal does not enter the new results. Our local estimate controls the marginal, the conditional average and the paired reflection simultaneously.

## Uniformity and sharpness

The pointwise Taylor argument for a fixed smooth direction is not uniform in curvature. The paper estimates the marginal by pulling the full double integral back to a ball. For the correlations the two endpoint laws agree after reversing direction. This allows a small-cosine cutoff to cost only a small multiple of the squared radial Sobolev norm, including for the contribution at the far end of a ray. For the rest of the rays, replacing the deformed endpoint by the spherical one uses the Lipschitz bound on the radial perturbation. The two estimates together use no common bound on second derivatives.

For normalized bodies close in Hausdorff distance the radial gradient is bounded by a constant times the square root of the shell distance. Averaging on an angular cap of that scale divided by a logarithm and using the reciprocal harmonic coefficients gives the sharp leading logarithm. The mean-square gradient of a smooth logarithmic cap gives the matching upper estimate. The centroid and volume adjustments are smaller than the maximum displacement. The lower and upper estimates use the same normalization of spherical measure.

## Algebra and counterchecks

The second-order coefficient vanishes on degree two at the proposed threshold. Expanded a spheroid through order three, keeping a common tangential azimuth for the specular product and two independent azimuths at the same height for the diffuse one. The independent script recomputes all three coefficients by rational binomial sums. A separate Cartesian quadrature using actual line-quadric intersections verifies the sign change and the central cubic coefficient at two orders. Direct quadrature after logarithmic rescaling of the cap energy checks its leading constant.

For the diameter estimate, searched even directional test polynomials numerically, rounded their coefficients, and then discarded the optimization results for proof purposes. An exact expansion and a separate rational calculation give the same maximum Bernstein coefficient on the two half intervals. The code rejects a smaller bound and a perturbed certificate. A useful normalization check is that the first moment against a directional test is uniform on directions after division by the mean length. The second moment of the test itself uses the cosine direction conditional on the wall normal.

## Remaining question

The sharp distance law is local. The statement on large diameter is global but leaves a compact range of shapes after normalization and closure. The argument does not assert existence of an extremizer in the original smooth positive-curvature class.
