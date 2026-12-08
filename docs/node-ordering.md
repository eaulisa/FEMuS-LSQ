# Reference cells and local node order

Indices below start at zero. These are the coordinates returned by the public
`reference_nodes(element, count)`. The field and physical geometry use this
same ordering, each at its own order. In 2D the third coordinate is ignored.
The direction from vertex 0 to vertex 1 is the first reference axis.

| Shape | Vertex nodes | Vertex and edge nodes | Full field or map |
|---|---:|---:|---:|
| Triangle | 3 | 6 | 7 |
| Quadrilateral | 4 | 8 | 9 |
| Tetrahedron | 4 | 10 | 15 |
| Wedge | 6 | 15 | 21 |
| Hexahedron | 8 | 20 | 27 |

Take the first `count` rows of the corresponding column. For example, HEX20
ends at index 19. Its first four edge midpoints lie on the bottom, the next
four on the top, and the last four on the vertical edges. HEX27 starts its six
face centers with the four side faces, followed by the bottom and top centers.
TRI7, TET15 and WEDGE21 include enriched nodes used by the upstream interpolant.

## 2D cells

| Local index | TRI7 | QUAD9 |
|---:|---|---|
| 0 | (0, 0) | (0, 0) |
| 1 | (1, 0) | (1, 0) |
| 2 | (0, 1) | (1, 1) |
| 3 | (1/2, 0) | (0, 1) |
| 4 | (1/2, 1/2) | (1/2, 0) |
| 5 | (0, 1/2) | (1, 1/2) |
| 6 | (1/3, 1/3) | (1/2, 1) |
| 7 | — | (0, 1/2) |
| 8 | — | (1/2, 1/2) |

## 3D cells

| Local index | TET15 | WEDGE21 | HEX27 |
|---:|---|---|---|
| 0 | (0, 0, 0) | (0, 0, 0) | (0, 0, 0) |
| 1 | (1, 0, 0) | (1, 0, 0) | (1, 0, 0) |
| 2 | (0, 1, 0) | (0, 1, 0) | (1, 1, 0) |
| 3 | (0, 0, 1) | (0, 0, 1) | (0, 1, 0) |
| 4 | (1/2, 0, 0) | (1, 0, 1) | (0, 0, 1) |
| 5 | (1/2, 1/2, 0) | (0, 1, 1) | (1, 0, 1) |
| 6 | (0, 1/2, 0) | (1/2, 0, 0) | (1, 1, 1) |
| 7 | (0, 0, 1/2) | (1/2, 1/2, 0) | (0, 1, 1) |
| 8 | (1/2, 0, 1/2) | (0, 1/2, 0) | (1/2, 0, 0) |
| 9 | (0, 1/2, 1/2) | (1/2, 0, 1) | (1, 1/2, 0) |
| 10 | (1/3, 1/3, 0) | (1/2, 1/2, 1) | (1/2, 1, 0) |
| 11 | (1/3, 0, 1/3) | (0, 1/2, 1) | (0, 1/2, 0) |
| 12 | (1/3, 1/3, 1/3) | (0, 0, 1/2) | (1/2, 0, 1) |
| 13 | (0, 1/3, 1/3) | (1, 0, 1/2) | (1, 1/2, 1) |
| 14 | (1/4, 1/4, 1/4) | (0, 1, 1/2) | (1/2, 1, 1) |
| 15 | — | (1/2, 0, 1/2) | (0, 1/2, 1) |
| 16 | — | (1/2, 1/2, 1/2) | (0, 0, 1/2) |
| 17 | — | (0, 1/2, 1/2) | (1, 0, 1/2) |
| 18 | — | (1/3, 1/3, 0) | (1, 1, 1/2) |
| 19 | — | (1/3, 1/3, 1) | (0, 1, 1/2) |
| 20 | — | (1/3, 1/3, 1/2) | (1/2, 0, 1/2) |
| 21 | — | — | (1, 1/2, 1/2) |
| 22 | — | — | (1/2, 1, 1/2) |
| 23 | — | — | (0, 1/2, 1/2) |
| 24 | — | — | (1/2, 1/2, 0) |
| 25 | — | — | (1/2, 1/2, 1) |
| 26 | — | — | (1/2, 1/2, 1/2) |

## Connecting a different local convention

1. Identify which host vertex corresponds to each reference vertex in the table. Apply the host-to-unit reference coordinate map to the host interpolation nodes and Gauss points.
2. For each library node `i`, find the unique host interpolation node with matching reference coordinates, including mid-edge, face and interior nodes. Denote its host index by `p[i]`. Check that the permutation uses each host node exactly once. A modal field must first be evaluated at these nodes.
3. Fill `psi[i] = host_psi[p_field[i]]` and `geometry[i] = host_coordinates[p_geometry[i]]`. Construct the two permutations independently when the interpolation orders differ. Use the same reference orientation for both.
4. Pass the transformed Gauss points in their existing array order and convert their ordinary reference weights by the reference-map determinant. The result has the same Gauss-point index as the input.

For standard FEMuS Gauss tables, tensor axes start on `[-1,1]`. On each such axis use `u = (xi + 1)/2` and divide the reference weight by two. For QUAD and HEX the total divisors are 4 and 8. For WEDGE only the axial coordinate changes, so the divisor is 2. TRI and TET use the unit simplex directly. The physical coordinates of mesh nodes require only the local permutation.

A centered cube supplied with a different face order can produce smooth-looking but incorrect interface weights. A reliable adapter check is to interpolate each physical coordinate of a known affine cell and reproduce a plane cut. The public contract test includes this check on all five shapes.
