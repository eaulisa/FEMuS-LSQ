#pragma once

#include <array>
#include <memory>
#include <vector>

namespace levelset_quadrature {

enum class Element { triangle, quadrilateral, tetrahedron, wedge, hexahedron };
using Point = std::array<double, 3>;

struct GaussPoint {
    Point coordinate;   // Unit reference cell, including the axial coordinate of a wedge.
    double weight;      // Ordinary reference weight, before multiplication by det DF.
};

// Kronrod node counts of the embedded pairs (3, 5, ..., 31).
struct OuterRules {
    unsigned regular_2d=15, tangent_2d=15, regular_3d=15, tangent_3d=15;
};

struct Weights {
    std::vector<double> positive;   // Physical volume on psi > 0.
    std::vector<double> negative;   // Physical volume on psi < 0.
    std::vector<double> interface;  // Physical length or area on psi = 0.
    unsigned long long warnings;    // Native adaptive moment tolerance diagnostics.
};

// FEMuS local order on the unit reference element. Lower orders use prefixes.
std::vector<Point> reference_nodes(Element element, unsigned count);

// Construct once per shape, moment degree and input rule. A Rule is movable.
class Rule {
public:
    Rule(Element element, unsigned degree, std::vector<GaussPoint> points, OuterRules outer = {});
    ~Rule();
    Rule(Rule&&) noexcept;
    Rule& operator=(Rule&&) noexcept;

    // Nodal scalar values and physical coordinates may use different orders.
    // Results include the base Gauss weights and the physical metric.
    Weights weights(const std::vector<double>& level_set,
                    const std::vector<Point>& geometry,
                    double absolute_tolerance = 1e-6,
                    double relative_tolerance = 1e-6) const;
private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace levelset_quadrature
