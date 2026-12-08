# Source and extraction

The source snapshot is [eaulisa/MyFEMuS at 67d4c8e225e56cd60429627421b9a8bc9176d8ad](https://github.com/eaulisa/MyFEMuS/commit/67d4c8e225e56cd60429627421b9a8bc9176d8ad). This was the head of `barbi-ex47-levelset-data` on 7 December 2026.

| Commit | Change on that branch |
|---|---|
| 67d4c8e2 | Extended bounded quadrature to tetrahedra and wedges. |
| 0a5e0916 | Reused constant metrics and removed repeated slice work. |
| 48b9d73b | Started 2D endpoint quadrature on four equal transformed panels. |
| 6a978594 | Introduced a shifted quadratic map at near-tangent slice endpoints. |
| baf97056 | Recognized affine element maps within unit-coordinate roundoff. |

## Production sources

`src/native/` contains the transitive header dependencies of the upstream
`src/quadrature/cutfem_ls/CutFemPreparedMoments.hpp` and two upstream enum
headers. These implement nodal interpolation, Bernstein certification, slice
and chart selection, boundary events, analytic fiber integration, surface
metrics, adaptive quadrature and diagnostics. The module is enclosed in
`levelset_quadrature::native` in the private translation unit, so its types
do not collide with a caller's FEMuS installation.

The upstream sources in that closure are byte-identical apart from
`EndpointStripQuadrature.hpp` (removed an unused Boost include) and
`GaussKronrodRules.hpp` (embedded numeric tables). `KronrodTables.hpp` holds
the 15 pairs of nonnegative nodes, Kronrod weights and Gauss weights returned
by the upstream rules on x86-64 with 80-bit long double. Entries are printed
with 24 significant digits. The distribution contains no Boost or Eigen code.

`src/quadrature.cpp` adapts the physical-weight calls to unit coordinates.
The volume projection acts on reference moments; its values are multiplied
by the nodal-map determinant at each Gaussian point. Surface moments already
carry the physical cofactor metric. A strict phase certificate permits direct
return of ordinary or zero volume weights. An uncertain sign follows the
upstream integration path, including the affine-simplex specialization.

`src/projector.cpp` implements the equivalent-polynomial fit for an arbitrary
caller-supplied rule. It uses products of shifted Legendre polynomials on tensor
factors and homogeneous Jacobi polynomials on simplices (triangle times line on
a wedge). For an orthogonal basis B, the returned reference weights are
`w_i * sum_j B_j(u_i) * moment(B_j) / integral(B_j^2)`. The monomial
coefficients of each B convert the native moment vector into its orthogonal
moments. This is the same continuous moment projection as the upstream inverse
Gram matrix. The implementation changes the numerical factorization and uses
long double for this step. The pointwise comparison against the original
multiprecision fitter measures the resulting difference.

The public API covers the physical measures in Section 4. The upstream
bounded fallback policy applies to optional inverse-metric tangential and
signed-normal requests, which belong to a different API. The strict fixture
tests exercise their native **adaptive** path, following the original
`--test-hex27-elements` replay. Bounded/fixed policy benchmarks, mesh/MPI
infrastructure, solvers and historical implementations are outside this package.

## Test and example inputs

* `tests/data/hex27_degree5.txt`, `hex20_degree5_moments.txt` and `hex8_degree5_moments.txt` are copies from the pinned `unittests/testCutFemWeightLSNative/data`. HEX20 and HEX8 retain the first 20 and 8 field nodes. Geometry always uses 27 coordinates.
* `tests/data/hex{8,20,27}_physical.txt` contain the two correction factors returned at all 216 points of each original degree-five rule by the unmodified FEMuS physical-weight class. `hex_gauss_degree10.txt` contains the corresponding input rule.
* `examples/data/femus_gauss.txt` contains the selected rules in `src/quadrature/*GaussLegendrePoints.cpp`. Blocks start with the FEMuS shape enum, moment degree and number of points. Each point is followed by its original reference weight.
* The torus Q2 check values are from the project's independent axial-fiber calculation, `torus_q2_volume_results.csv`, at N = 2–32. The N = 1 interpolant has no interior.

The two programs under `tests/upstream/` are optional fixture exporters, excluded from the standalone build. To regenerate the data, compile them in a separate checkout of the pinned repository. Only regenerating the physical oracle needs the original project's Boost and Eigen headers. For example, with `FEMUS`, `BOOST_INCLUDE`, `EIGEN_INCLUDE` and `LSQ` set to the source/include roots, run

```sh
c++ -std=c++17 -O2 -I"$FEMUS/src/enums" -I"$FEMUS/src/quadrature" \
    -I"$FEMUS/src/quadrature/cutfem_ls" -I"$BOOST_INCLUDE" -I"$EIGEN_INCLUDE" \
    "$LSQ/tests/upstream/export_physical.cpp" "$FEMUS"/src/quadrature/*Gauss*Points.cpp -o export_physical
./export_physical --gauss > hex_gauss_degree10.txt
for n in 8 20 27; do
    ./export_physical "$LSQ/tests/data/hex27_degree5.txt" "$n" > "hex${n}_physical.txt"
done
c++ -std=c++17 -O2 -I"$FEMUS/src/enums" -I"$FEMUS/src/quadrature" \
    "$LSQ/tests/upstream/export_gauss.cpp" "$FEMUS"/src/quadrature/*Gauss*Points.cpp -o export_gauss
./export_gauss > femus_gauss.txt
```

For the original strict criteria, compile the upstream standalone test directory
`unittests/testCutFemWeightLSNative` and select
`ctest -V -R '^cutfem_hex(8|20|27)_elements$'` from its build directory.
The original code, fixture licenses and notices are preserved under the
upstream LGPL version 2.1 license.
