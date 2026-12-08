# LevelSetQuadrature

A small C++17 library for integrating over the two sides of a finite-element\
level set and its zero interface. Supply the nodal field, physical coordinates\
of one element, and your own Gaussian rule. The library returns three physical\
weights at **each of your original points, in the order you supplied them**.\
It builds with a C++17 standard library and CMake.

## Build and install

From the project root, run

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$PWD/install"
cmake --build build --parallel
cmake --install build
```

Save the C++ example below as `main.cpp` and use this `CMakeLists.txt` in the same directory.

```cmake
cmake_minimum_required(VERSION 3.16)
project(Rectangle LANGUAGES CXX)
find_package(LevelSetQuadrature CONFIG REQUIRED)
add_executable(rectangle main.cpp)
target_link_libraries(rectangle PRIVATE LevelSetQuadrature::levelset_quadrature)
```

Configure that project's build with `-DCMAKE_PREFIX_PATH=/absolute/path/to/install`.\
You can also use `add_subdirectory(path/to/levelset-quadrature)` and link the same target.\
Examples and tests are opt-in. To build a shared library, set `-DBUILD_SHARED_LIBS=ON`.

## First element

The rectangle is two units wide and three high. The vertical cut at physical\
`x = 0.5` encloses positive area 1.5 and has interface length 3. The caller\
supplies a four-point Gaussian rule on the unit square.

```cpp
#include <levelset_quadrature/quadrature.hpp>
#include <cmath>
#include <iostream>
#include <numeric>
#include <vector>

int main() {
    const double offset = 0.5 / std::sqrt(3.0);
    std::vector<levelset_quadrature::GaussPoint> gauss;
    for (double v : {0.5 - offset, 0.5 + offset}) {
        for (double u : {0.5 - offset, 0.5 + offset}) gauss.push_back({{u, v, 0.0}, 0.25});
    }

    const auto shape = levelset_quadrature::Element::quadrilateral;
    const levelset_quadrature::Rule rule(shape, 1, gauss);
    auto geometry = levelset_quadrature::reference_nodes(shape, 4);
    std::vector<double> psi;
    for (auto& node : geometry) {
        node[0] *= 2.0;
        node[1] *= 3.0;
        psi.push_back(0.5 - node[0]);
    }

    const auto w = rule.weights(psi, geometry);
    std::cout << std::accumulate(w.positive.begin(), w.positive.end(), 0.0) << ' ';
    std::cout << std::accumulate(w.negative.begin(), w.negative.end(), 0.0) << ' ';
    std::cout << std::accumulate(w.interface.begin(), w.interface.end(), 0.0) << '\n';
}
```

## Input and assembly contract

| Input          | Convention                                                                                                                                                                                                                                                                                    |
| -------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `Element`      | Triangle, quadrilateral, tetrahedron, wedge or hexahedron.                                                                                                                                                                                                                                    |
| `level_set[i]` | Value of the caller's field at interpolation node `i`. For an analytical field, evaluate it at each physical field node first. The library integrates the nodal interpolant. For a curved pullback prescribed on the reference cell, sample that pullback there.                              |
| `geometry[i]`  | Physical coordinates of interpolation node `i`. Coordinates and field may use different supported nodal counts. Geometry must define an orientation-preserving regular map. The code checks its Jacobian at the supplied Gauss points.                                                        |
| `GaussPoint`   | Unit-reference coordinates and the original reference integration weight. The weight sum is 1 on a square or cube, 1/2 on a triangle or wedge, and 1/6 on a tetrahedron. Coordinates are stored in `{u,v,w}`; only the first two are used in 2D.                                              |
| `degree`       | Total degree `m` of the fitted moments. Accepted range 1–18, matching the upstream base-table range through degree 37. The paper benchmarks exercise degrees through 11. The caller's rule must integrate total degree `2m`. The constructor numerically verifies this on the reference cell. |
| Tolerances     | `weights(psi, geometry, abs_tol, rel_tol)`, default `1e-6` for both. These control adaptive moment estimates. `w.warnings` counts unmet native estimates for that call.                                                                                                                       |
| Embedded rules | Optional fourth constructor parameter `OuterRules`. The default uses 7/15 in all directions. The paper examples select 3/7 on regular intervals and 7/15 at tangencies, as in the FEMuS benchmark launcher.                                                                                   |

See the [local numbering tables and permutation procedure](docs/node-ordering.md) before adapting a host code. The unit cell is a tensor product of unit intervals, the standard right simplex, or the unit triangle times a unit interval for a wedge.

### What goes in the Gauss loop?

**In FEMuS, the volume array `weightOmega` is a phase multiplier. The call to `fe->Jacobian(coordX, ig, physicalWeight, ...)` supplies the Gauss weight times the volume determinant. In this standalone API, `w.positive[q]` and `w.negative[q]` are the products ready for assembly.** The physical surface metric enters at a different stage, when the library constructs the interface moments.

Let $F$ map the reference cell to the physical element $K$, $J=DF$, and $G(\xi)=\psi_h(F(\xi))$. The physical regions are $K^\pm=\{x\in K\mid \pm\psi_h(x)>0\}$ and $\Gamma=\{x\in K\mid \psi_h(x)=0\}$. In the table, $x_q=F(\xi_q)$ and $f_+$, $f_-$ and $g$ are the caller's physical integrands evaluated at $x_q$.

| Integral                                        | FEMuS `ex44_test` Gauss-loop contribution          | Standalone `Rule::weights` Gauss-loop contribution |
| ----------------------------------------------- | -------------------------------------------------- | -------------------------------------------------- |
| Positive volume $\int_{K^+} f_+\,\mathrm{d}x$  | `f_plus * physicalWeight * weightOmega[ig]`        | `f_plus * w.positive[q]`                           |
| Negative volume $\int_{K^-} f_-\,\mathrm{d}x$  | `f_minus * physicalWeight * (1 - weightOmega[ig])` | `f_minus * w.negative[q]`                          |
| Physical interface $\int_\Gamma g\,\mathrm{d}S$ | `g * fe->GetGaussWeight(ig) * weightGamma[ig]`     | `g * w.interface[q]`                               |

The FEMuS column uses the native `GetPhysicalSurfaceWeightsFromLevelSetData` overload. The positive-volume and interface expressions appear directly in the benchmark. The negative-volume row uses the complementary phase from the multiphase application. Each API uses its own reference coordinate convention. At corresponding points, the complete products in the two columns approximate the same physical integrals. [FEMuS benchmark Gauss loop](https://github.com/eaulisa/MyFEMuS/blob/67d4c8e225e56cd60429627421b9a8bc9176d8ad/applications/MultiPhase/ex44_test/IntegrateCut.hpp#L365-L388) · [FEMuS phase complement](https://github.com/eaulisa/MyFEMuS/blob/67d4c8e225e56cd60429627421b9a8bc9176d8ad/applications/MultiPhase/ex44/ex44.cpp#L1496-L1514)

#### Volume — where the determinant enters

1. **Moment fitting.** In Eq. (3.3) of the paper, $M_\alpha^+=\int_{\widehat K}\xi^\alpha H(G(\xi))\,\mathrm{d}\xi$. These are moments of the phase indicator on the reference cell. Their fitted polynomial $p_+$ depends on the nodal level set. The physical volume determinant is applied **after** this fit.
2. **FEMuS assembly.** `weightOmega[ig]` is the fitted $p_+(\xi_q)$. For the overload taking the Gauss **index** `ig`, `physicalWeight` is $b_q\det J_q$, where $b_q$ is the ordinary FEMuS reference Gauss weight. This explains the two factors in `physicalWeight * weightOmega[ig]`. [2D Jacobian implementation](https://github.com/eaulisa/MyFEMuS/blob/67d4c8e225e56cd60429627421b9a8bc9176d8ad/src/fe/ElemType.hpp#L1060-L1094) · [3D Jacobian implementation](https://github.com/eaulisa/MyFEMuS/blob/67d4c8e225e56cd60429627421b9a8bc9176d8ad/src/fe/ElemType.hpp#L1304-L1352)
3. **Standalone return.** On the unit reference cell, `Projector::apply` first produces `pos` $=b_qp_+(\xi_q)$. `Rule::weights` then sets `positive[q] = pos * det[q]` and `negative[q] = (b_q - pos) * det[q]`. Here $b_q$ is the caller's original **reference** weight and `det[q]` is the determinant of the unit-to-physical map. When using these arrays, replace the entire host volume-weight product. Multiplying by `JxW` or by `detJ` again would apply the volume metric twice. [Projector](src/projector.cpp) · [Returned weights](src/quadrature.cpp)

A pointwise assembly check is $w_q^+ + w_q^- = b_q\det J_q$ up to roundoff. Evaluate both phase integrands at the supplied Gauss points. The equivalent-polynomial weights can be signed, and selecting points by the sign of $G(\xi_q)$ would apply a second phase restriction.

#### Physical surface — which metric is already fitted

For a regular interface, Eq. (3.3) uses

$$
M_\alpha^\Gamma=\int_{\widehat K}\xi^\alpha\,
\delta(G(\xi))\,\left\lVert\mathrm{cof}(J(\xi))\nabla_\xi G(\xi)\right\rVert\,\mathrm{d}\xi,
\qquad \mathrm{cof}(J)=\det(J)J^{-T}.
$$

The Dirac factor localizes the integral on the zero set. The cofactor-gradient magnitude converts it to **physical length in 2D or physical area in 3D**. Both enter the fitted surface polynomial $p_\Gamma$. FEMuS returns its value as `weightGamma[ig]` and the caller multiplies by the **ordinary reference Gauss weight**. The standalone projector already includes that reference weight and returns the product as `w.interface[q]`. In either loop the only remaining multiplier is the physical integrand $g(x_q)$ once the complete quadrature weight in the table has been formed. A further `detJ`, surface Jacobian, Dirac factor or level-set gradient magnitude would duplicate part of the measure.

The multiphase driver illustrates the distinction with different variable names. In its active `geometrySurfaceWeights` branch, `weightCFInt` is the volume phase multiplier, `weightCF` is the physical-surface multiplier, and `dsN` is set to 1. The driver forms `surfaceWeight = GetGaussWeightPointer()[ig] * weightCF[ig]`. Terms such as surface tension `sigma`, the tangential projector and the optional axisymmetric radius still belong to the weak form. [Surface metric branch](https://github.com/eaulisa/MyFEMuS/blob/67d4c8e225e56cd60429627421b9a8bc9176d8ad/applications/MultiPhase/ex44/ex44.cpp#L1631-L1638) · [Volume and surface assembly](https://github.com/eaulisa/MyFEMuS/blob/67d4c8e225e56cd60429627421b9a8bc9176d8ad/applications/MultiPhase/ex44/ex44.cpp#L1686-L1743)

**What the caller evaluates.** For a diffusion entry, supply $f_\pm=\kappa_\pm\nabla_x N_a\cdot\nabla_x N_b$, including the gradient transformation $\nabla_x N=J^{-T}\nabla_\xi N$. For a surface mass entry, supply $g=\beta N_aN_b$. For an oriented flux, supply $g=\boldsymbol v\cdot\boldsymbol n$ with the chosen normal orientation. The rule uses the original volume Gauss points, which can lie off the interface. If $g$ is defined only on $\Gamma$, choose an extension into the element with the prescribed interface trace.

For the rectangle in **First element**, the following loop integrates $1+x$ in each phase and $2+y$ on the interface. Insert it after the call to `rule.weights` in `main.cpp`. It prints `1.875 10.125 10.5`.

```cpp
double positive = 0.0, negative = 0.0, interface_integral = 0.0;
for (std::size_t q = 0; q < gauss.size(); ++q) {
    const double x = 2.0 * gauss[q].coordinate[0];
    const double y = 3.0 * gauss[q].coordinate[1];
    positive += (1.0 + x) * w.positive[q];
    negative += (1.0 + x) * w.negative[q];
    interface_integral += (2.0 + y) * w.interface[q];
}
std::cout << positive << ' ' << negative << ' ' << interface_integral << '\n';
```

**Check with a varying determinant.** On a QUAD9 with $F(u,v)=(2u,(3+u)v)$ and $G(u,v)=1/4-u$, the unit-coordinate volume determinant is $6+2u$. For a constant integrand, the exact positive area is $25/16$, the negative area is $87/16$, and the interface length is $13/4$. Running the native FEMuS call and the standalone call with the same nine Gauss points ($m=2$) reproduced all three values within $8\times10^{-14}$. Across the three complete weight arrays, the largest absolute difference between corresponding points was approximately $2.22\times10^{-16}$.

If a regular zero set coincides with an element face, that element contributes half the physical measure of the coincident portion. Two adjacent elements sharing the interface then contribute its full measure. On the unit square, `G(u,v) = u` gives interface length 0.5, while `G(u,v) = u - 0.5` gives 1.

For polynomial accuracy choose `m` large enough for the total degree of `(f o F) det DF` for volume, and of `f o F` for the surface. Use the maximum if computing both. Curved geometry, interpolation errors and moment tolerances affect the result. Singular or identically zero fields can make an interface measure undefined. An identically zero field, incompatible nodal counts, nonfinite input, or an invalid Gaussian rule raises a C++ exception.

At high moment degrees, cancellation in the conversion from monomial to orthogonal moments can affect the final integral. The adaptive tolerances and `w.warnings` cover the native moments. See the [degree-18 plane-cut check](docs/validation.md#high-degree-plane-cut).

Reuse a `Rule` across elements with the same shape, Gaussian rule and degree. Its reference projector is built once. Each `weights` call owns its geometry and integration workspace.

## Examples and verification

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DLSQ_BUILD_TESTS=ON -DLSQ_BUILD_EXAMPLES=ON
cmake --build build --parallel
cd build
ctest -LE upstream-strict --output-on-failure
```

This runs the public API contract, the three paper benchmarks and all 49 recorded cells at each of the three HEX field orders. Run `ctest -L upstream-strict --output-on-failure` for the historical FEMuS moment diagnostics, or `ctest --output-on-failure` for both groups. The three historical targets report failures on the pinned FEMuS revision. The [validation report](docs/validation.md) lists the affected cells and measured errors.

From the project root, each paper example writes a CSV to standard output.

```sh
./build/examples/lsq_balls > balls.csv
./build/examples/lsq_nonconvex > nonconvex.csv
./build/examples/lsq_torus > torus.csv
```

The optional command-line argument is the path to `examples/data/femus_gauss.txt` when running elsewhere.\
See the [benchmark definitions](examples/README.md) and [source provenance](docs/provenance.md).

## Citation and license

`CITATION.cff` contains draft software metadata for review. Confirm the\
software title and author list and add the release tag, repository URL and\
archival DOI when publishing. The native FEMuS sources use LGPL version 2.1.\
The license text is included in [LICENSE](LICENSE).
