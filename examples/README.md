# Reproduce Section 4

Every executable calls the installed public C++ interface through the same
CMake target a host application uses. Run from the repository root, or pass
the path to `examples/data/femus_gauss.txt` as the single argument. The file
contains only the ordinary Gaussian formulas used here, in their original
FEMuS order and precision. `paper_gauss.hpp` converts them to unit-reference
coordinates and weights. The outputs are standalone CSV tables.

| Executable | Paper | Configuration | Output |
|---|---|---|---|
| `lsq_balls` | §4.1, Tables 1–3 | TRI7, QUAD9, TET15, WEDGE21, HEX27, each with three integrands | Integral, reference and relative error for positive volume and physical interface |
| `lsq_balls` | §4.2, Table 4 | Same shapes and integrands with the two specified maps and ε = 0.5 | Same columns, with the curved analytic references |
| `lsq_nonconvex` | §4.3, Figs. 6–7 | QUAD9 and HEX27, five values of C, three tolerances | 30 rows for the native method, with reference and relative error for both measures |
| `lsq_torus` | §4.4, Fig. 8 | HEX27, N = 1, 2, 4, 8, 16, 32 on the cube of side 2.8 | Volume, exact volume, relative error, adjacent order and Gauss counts |

**Balls.** The level set is sampled before deformation. Integrands are evaluated at the mapped Gaussian points in physical coordinates. The radial exponents are 0, 2 and 4. Affine degrees are 1, 2 and 4. Curved degrees are 2, 6 and 10 in 2D and 3, 7 and 11 in 3D. Both moment tolerances are `1e-6`. The reference code evaluates the Appendix A volume formulas and the independent smooth boundary parametrization A.10. The affine formulas follow by setting the deformation parameter to zero.

**Nonconvex interfaces.** The 2D coefficients in Eq. 4.11 are both 8. For Eq. 4.12 both are 4 and the coordinates are doubled. The example evaluates the Appendix B meridian independently, parameterized by sine and cosine. Dyadic panels near the equator resolve the high-curvature layer for large C. The `surface` column is physical length or area. Tolerances are absolute and relative tolerances on adaptive moments. Each CSV also gives the actual relative integration error.

**Torus.** Section 4.4 describes six adaptive refinement levels. The upstream torus driver marks every element at each refinement, so the six resulting grids are uniform. The standalone driver generates these directly and resamples the analytical field at all 27 nodes of every cell. As upstream does, it uses the negative of Eq. 4.13 so the interior has positive sign. The analytic volume is `2*pi*pi*R*r*r` with `R=1`, `r=0.2`. Eight Gaussian points per contributing element are counted for volume assembly. The CSV separately lists all background points. On the single coarsest cell the interpolated interior has zero volume. Its zero contributing-point count cannot be displayed on a log axis. The independent Q2 volumes were obtained by integrating axial fibers of the same nodal interpolant, without using the cut-cell kernel; they check the numerical method against the discrete geometry.

The figures of element shapes and interfaces and the external-comparison curves are not required to run these tests. The CSVs provide all native integral data for the tables and error plots. No CFD or nonlocal PDE driver is involved.
