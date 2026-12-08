# Numerical validation of the review snapshot

**The physical-weight comparisons pass on all 147 recorded field/geometry combinations.** The standalone public API and the native examples pass seven CTest targets. The three additional strict replay targets fail on the same 16 field/element combinations as the unmodified upstream test executable. Both outcomes are part of this review.

The runs used Linux x86-64, GCC 14.2.0, 80-bit long double and a CMake Release build. A separate program used the installed public header and `find_package`, linked to each of the static and shared packages, and reproduced positive area 1.5, negative area 4.5 and interface length 3. The standalone library and all tests run using the C++ standard library. The independently built upstream oracle used Eigen 3.4 and Boost 1.74.

## Benchmarks in the manuscript

| Paper case | Executed cases | Largest relative volume error | Largest relative interface error |
|---|---:|---:|---:|
| §4.1 affine, Table 3 | 5 shapes × 3 functions | 2.196e-11 | 7.997e-12 |
| §4.2 curved, Table 4 | 5 shapes × 3 functions | 1.074e-11 | 2.112e-12 |
| §4.3 nonconvex, τ = 1e-4 | 2 shapes × 5 values of C | 5.694e-4 | 6.864e-8 |
| §4.3 nonconvex, τ = 1e-6 | 2 shapes × 5 values of C | 1.989e-10 | 1.655e-8 |
| §4.3 nonconvex, τ = 1e-8 | 2 shapes × 5 values of C | 1.976e-14 | 5.535e-11 |

All cases use the original reference Gauss points and weights. The first two benchmarks check both relative errors against 1e-10. The nonconvex example checks both absolute errors against `tau * (1 + abs(reference))`. At small volumes an absolute moment tolerance can give a larger relative volume error. For example, at C = 160000, τ = 1e-4 on HEX27, the reference volume is 0.00152264429 and the relative volume error is 5.694e-4. An independent 50-decimal calculation of the Appendix B integral and volume formulas agreed with all printed nonconvex reference values within 2.2e-16 relative. No benchmark reported an adaptive warning.

| Torus N | Relative error | Adjacent order | Contributing assembly points |
|---:|---:|---:|---:|
| 1 | 1 | — | 0 |
| 2 | 3.182059e-1 | 1.652 | 64 |
| 4 | 5.280502e-3 | 5.913 | 256 |
| 8 | 6.796195e-4 | 2.958 | 640 |
| 16 | 2.363911e-5 | 4.845 | 3,200 |
| 32 | 2.534354e-6 | 3.221 | 17,024 |

On N = 32 the computed volume is 0.7895663510413344, against the analytic
0.7895683520871487. Across all six levels the largest absolute difference from
an independent integration of the **discrete Q2 geometry** is 6.5e-12.
The four principal benchmark CSVs for review are [affine and curved balls](validation/balls.csv),
[nonconvex measures](validation/nonconvex.csv), [torus refinement](validation/torus.csv)
and [recorded HEX cases](validation/recorded_hex.csv).

## High-degree plane cut

On the unit square take the four-node field $G(u,v)=a-u$ with $a=7/8$. For each moment degree $m$, integrate the shifted Legendre polynomial $P_m(2u-1)$ with the public positive and interface weights. Use the tensor product of the example generator's $(m+1)$-point Gauss rules and set both moment tolerances to `1e-13`. The exact positive integral is $[P_{m+1}(2a-1)-P_{m-1}(2a-1)]/[2(2m+1)]$, and the exact interface integral is $P_m(2a-1)$.

| Moment degree | Absolute positive-integral error | Absolute interface-integral error |
|---:|---:|---:|
| 5 | 3.79e-17 | 1.33e-16 |
| 10 | 4.92e-15 | 1.10e-13 |
| 14 | 8.67e-12 | 5.14e-11 |
| 16 | 8.97e-11 | 1.40e-9 |
| 18 | 1.57e-9 | 2.84e-8 |

All five calls returned zero native warnings on Linux x86-64 with GCC 14.2 and 80-bit `long double`. The moment-to-weight conversion combines monomial moments with increasingly large coefficients. Its roundoff is outside the native adaptive error estimate.

## Recorded cell comparisons

Each case uses all 27 original geometric nodes, degree five, absolute and relative tolerances of 1e-8, and all 216 original Gaussian points. We independently compiled the original `CutFemWeight_LS<double,cpp_bin_float_quad>` physical-surface method. Its two output arrays at every point are stored as test data. Accounting for the ordinary FEMuS Gaussian weight and the physical metric gives **63,504 pointwise comparisons** through the public standalone API.

| Field order | Public physical comparisons | Worst normalized volume difference | Worst normalized surface difference | Strict passes, standalone | Strict passes, original FEMuS |
|---|---:|---:|---:|---:|---:|
| HEX8 | 49/49 cells | 6.063e-14 | 2.152e-15 | 37/49 | 37/49 |
| HEX20 | 49/49 cells | 6.575e-14 | 2.820e-15 | 48/49 | 48/49 |
| HEX27 | 49/49 cells | 6.962e-14 | 2.507e-15 | 46/49 | 46/49 |

The normalized differences are absolute differences of physical quadrature
weights divided by `abs(w_unit) * det(J_unit)` for volume and
`abs(w_unit) * det(J_unit)^(2/3)` for surface; the recorded maps are affine.
The comparison threshold is 1e-11 for both. All public calls reported zero
warnings. A separate analytical plane-cut test covers all 45 supported
field-order/geometry-order pairings. It checks the two phase measures,
interface measure and pointwise complement. The test also exercises custom
Gauss-point permutations, duplicated nodes with split weights, pure phases
and invalid inputs.

### Strict upstream criteria

The historical fixture contains five columns per monomial: reference positive volume, inverse-metric tangential density and three signed-normal densities. Its five-component and two-component calls must agree on their shared weights. The test checks all 56 monomials through degree five. The upstream mixed-error threshold is 1e-8. For tangential moments an additional relative error threshold of 1e-8 applies even to tiny references.

| Field | IDs failing the original criteria in both implementations |
|---|---|
| HEX8 | 62641, 62648, 74158, 0, 27972, 5091, 17138, 66965, 1743, 17139, 27976, 74161 |
| HEX20 | 17139 |
| HEX27 | 40139, 17138, 1743 |

For HEX8 four cases exceeded the mixed criterion and twelve exceeded the
tangential relative criterion. Some tangential reference moments are very
small; for example the HEX8 row set for cell 74161 ranges from 1.38e-19 to
1.13e3 in this column. HEX20 cell 17139 exceeded the mixed criterion.
HEX27 cells 40139 and 17138 have worst mixed errors about 1.09e-8 and
1.13e-8. On HEX27 cell **1743** the original adaptive tangential/normal replay
exhausted its integration budget and had a worst scaled tangential error of
**0.193387**. This also occurred in the standalone replay. The physical
surface API on that same cell agrees pointwise with the independent original
physical-surface calculation. Agreement between the two codes is an
equivalence check; analytic and independent moment references test accuracy.

Both runs agreed on the shared two-/five-component outputs and exercised the predicted-budget retry on HEX27 cell 12972. Raw upstream messages with the failed IDs and worst components are in [upstream-strict.txt](validation/upstream-strict.txt). All three strict test targets retain their failure exit status.
