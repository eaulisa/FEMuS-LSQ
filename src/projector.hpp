#pragma once
#include "levelset_quadrature/quadrature.hpp"
#include <cstddef>
#include <utility>

namespace levelset_quadrature::detail {

using Index = std::array<unsigned,3>;
class Projector {
public:
    Projector(Element shape, unsigned degree, const std::vector<GaussPoint>& rule);
    std::vector<long double> apply(const std::vector<long double>& moments,
                                   std::size_t offset = 0) const;
    std::size_t size() const { return expansion_.size(); }
private:
    std::vector<std::vector<std::pair<std::size_t,long double>>> expansion_;
    std::vector<std::vector<long double>> values_;
};

} // namespace levelset_quadrature::detail
