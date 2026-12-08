#include "levelset_quadrature/quadrature.hpp"
#include "native_kernel.hpp"
#include "projector.hpp"

namespace levelset_quadrature {
namespace {
namespace moments = native::FELevelSetMoments;
using Geometry = std::vector<std::vector<double>>;
using Jacobian = std::array<std::array<long double,3>,3>;

native::GeomElType native_shape(Element e) {
    switch (e) {
        case Element::triangle: return native::TRI;
        case Element::quadrilateral: return native::QUAD;
        case Element::tetrahedron: return native::TET;
        case Element::wedge: return native::WEDGE;
        case Element::hexahedron: return native::HEX;
    }
    throw std::invalid_argument("Unknown reference element.");
}

long double positive_determinant(const Jacobian& j,unsigned dim) {
    long double det;
    if (dim==2) {
        det = j[0][0]*j[1][1]-j[0][1]*j[1][0];
    } else {
        const long double minor0 = j[1][1]*j[2][2]-j[1][2]*j[2][1];
        const long double minor1 = j[1][0]*j[2][2]-j[1][2]*j[2][0];
        const long double minor2 = j[1][0]*j[2][1]-j[1][1]*j[2][0];
        det = j[0][0]*minor0-j[0][1]*minor1+j[0][2]*minor2;
    }
    if (!std::isfinite(det) || det<=0) throw std::domain_error("Nonpositive or nonfinite geometry Jacobian at a supplied Gauss point.");
    return det;
}

// Evaluate the nodal-map Jacobian at every supplied point, including exterior simplex nodes.
std::vector<long double> determinants(native::GeomElType shape, const Geometry& geometry, const std::vector<GaussPoint>& points) {
    const unsigned dim=geometry.size();
    std::vector<std::vector<long double>> coefficients(dim);
    bool affine = true;
    for (unsigned p=0; p<dim; ++p) {
        std::vector<long double> centered(geometry[p].begin(),geometry[p].end());
        for (auto& x : centered) x-=geometry[p][0];
        native::CutFemLevelSetData::ExpandNodalPolynomial(shape,centered,coefficients[p]);
        // Linear monomials occupy the powers of three in the base-three exponent layout.
        for (std::size_t n=2; affine && n<coefficients[p].size(); ++n) {
            if (n!=3 && n!=9 && coefficients[p][n]!=0) affine=false;
        }
    }
    if (affine) {
        Jacobian j{};
        unsigned stride=1;
        for (unsigned d=dim; d-- >0;) {
            for (unsigned p=0; p<dim; ++p) j[p][d]=coefficients[p][stride];
            stride*=3;
        }
        return std::vector<long double>(points.size(),positive_determinant(j,dim));
    }
    std::vector<long double> result;
    result.reserve(points.size());
    for (const auto& point : points) {
        Jacobian j{};
        std::array<std::array<long double,3>,3> powers{};
        for (unsigned d=0; d<dim; ++d) {
            const long double x=point.coordinate[d];
            powers[d]={1,x,x*x};
        }
        for (std::size_t n=1; n<coefficients[0].size(); ++n) {
            std::array<unsigned,3> index{};
            auto encoded=n;
            for (unsigned d=dim; d-- >0;) { index[d]=encoded%3; encoded/=3; }
            for (unsigned d=0; d<dim; ++d) {
                if (!index[d]) continue;
                long double derivative=index[d];
                for (unsigned a=0; a<dim; ++a) derivative*=powers[a][index[a]-(a==d)];
                for (unsigned p=0; p<dim; ++p) j[p][d]+=coefficients[p][n]*derivative;
            }
        }
        result.push_back(positive_determinant(j,dim));
    }
    return result;
}

double finite_weight(long double x) {
    const double weight=static_cast<double>(x);
    if (!std::isfinite(weight)) throw std::overflow_error("Physical quadrature weight exceeds double range.");
    return weight;
}
}

std::vector<Point> reference_nodes(Element element,unsigned count) {
    const auto shape=native_shape(element);
    native::CutFemLevelSetData::NodalFamily(shape,count);
    const auto& native_points=native::CutFemLevelSetData::GetUnitReferenceNodes(shape);
    std::vector<Point> points;
    for (unsigned i=0; i<count; ++i)
        points.push_back({double(native_points[i][0]),double(native_points[i][1]),double(native_points[i][2])});
    return points;
}

struct Rule::Impl {
    native::GeomElType shape;
    unsigned degree, dimension;
    std::vector<GaussPoint> points;
    detail::Projector projector;
    moments::OuterQuadratureRules outer;

    Impl(Element e,unsigned m,std::vector<GaussPoint> g,OuterRules selected)
        : shape(native_shape(e)),degree(m),dimension(shape==native::TRI||shape==native::QUAD ? 2 : 3),
          points(std::move(g)),projector(e,m,points),
          outer{selected.regular_2d,selected.tangent_2d,selected.regular_3d,selected.tangent_3d,4} { outer.Validate(); }
};

Rule::Rule(Element e,unsigned degree,std::vector<GaussPoint> points,OuterRules outer)
    : impl_(std::make_unique<Impl>(e,degree,std::move(points),outer)) {}
Rule::~Rule()=default;
Rule::Rule(Rule&&) noexcept=default;
Rule& Rule::operator=(Rule&&) noexcept=default;

Weights Rule::weights(const std::vector<double>& psi,const std::vector<Point>& nodes,
                      double absolute,double relative) const {
    if (!impl_) throw std::logic_error("Rule was moved from.");
    const auto& rule=*impl_;
    if (!(absolute>0) || relative<0 || !std::isfinite(absolute) || !std::isfinite(relative))
        throw std::invalid_argument("Invalid adaptive quadrature tolerances.");
    native::CutFemLevelSetData data(rule.shape,psi);
    const int phase=data.GetPhase();
    if (phase==0 && data.IsIdenticallyZero()) throw std::domain_error("The interface of an identically zero field is undefined.");
    native::CutFemLevelSetData::NodalFamily(rule.shape,nodes.size());
    Geometry geometry(rule.dimension);
    for (unsigned p=0; p<rule.dimension; ++p)
        for (const Point& x : nodes) geometry[p].push_back(x[p]);
    const auto det=determinants(rule.shape,geometry,rule.points);
    const auto n=rule.points.size();
    Weights output{std::vector<double>(n),std::vector<double>(n),std::vector<double>(n),0};
    std::vector<long double> volume,surface;
    if (phase==0) {
        const auto before=moments::QuadratureWarningCount();
        moments::QuadratureWarningScope scope("levelset_quadrature physical weights");
        moments::PreparedMomentWorkspace workspace;
        std::vector<long double> raw,errors,positive,boundary;
        const bool simplex=rule.shape==native::TRI || rule.shape==native::TET;
        if (simplex && psi.size()<native::CutFemLevelSetData::NodalCount(rule.shape,native::SECOND)
            && moments::AffineSimplexMoments(data,rule.degree,&geometry,true,false,-1,absolute,relative,
                                             workspace,positive,boundary)) {
            raw=std::move(positive);
            raw.insert(raw.end(),boundary.begin(),boundary.end());
        } else if (rule.dimension==2) {
            moments::IntegratePlanar(data,rule.degree,absolute,relative,true,&geometry,0,0,rule.outer,
                                     false,-1,true,workspace,raw,errors);
        } else {
            moments::IntegrateSpatial(data,rule.degree,absolute,relative,true,&geometry,0,0,rule.outer,
                                      false,-1,true,workspace,raw,errors);
        }
        volume=rule.projector.apply(raw);
        surface=rule.projector.apply(raw,rule.projector.size());
        output.warnings=moments::QuadratureWarningCount()-before;
    }
    for (std::size_t i=0; i<n; ++i) {
        const long double full=rule.points[i].weight;
        const long double pos=phase==0 ? volume[i] : (phase>0 ? full : 0);
        output.positive[i]=finite_weight(pos*det[i]);
        output.negative[i]=finite_weight((full-pos)*det[i]);
        if (phase==0) output.interface[i]=finite_weight(surface[i]);
    }
    return output;
}
}
