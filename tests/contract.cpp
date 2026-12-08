#include "../examples/gauss.hpp"
#include <algorithm>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace {
using namespace examples;
void check(bool condition,const char* message) {
    if (!condition) throw std::runtime_error(message);
}
void close(double a,double b) {
    check(std::isfinite(a) && std::abs(a-b)<2e-12*(1+std::abs(b)),"Wrong physical integral or weight.");
}
template<class F> void invalid(F f) {
    try { f(); } catch (const std::invalid_argument&) { return; } catch (const std::domain_error&) { return; }
    throw std::runtime_error("Invalid input was accepted.");
}
double sum(const std::vector<double>& v) { return std::accumulate(v.begin(),v.end(),0.); }

void family(Element e,unsigned linear,unsigned middle,unsigned quadratic,unsigned d) {
    const bool tensor=e==Element::quadrilateral || e==Element::hexahedron;
    const bool tet=e==Element::tetrahedron;
    const double measure=tet ? 1./6 : (tensor ? 1 : .5);
    const double det=d==2 ? 6 : 24;
    const auto g=gauss(e,2);
    Rule rule(e,2,g);
    for (unsigned n:{linear,middle,quadratic}) {
        const auto nodes=reference_nodes(e,n);
        std::vector<double> field;
        for (const auto& p:nodes) field.push_back(.5-p[0]);
        for (unsigned count:{linear,middle,quadratic}) {
            auto geometry=reference_nodes(e,count);
            for (auto& p:geometry) { p[0]=2*p[0]+1; p[1]=3*p[1]-1; p[2]=4*p[2]+2; }
            const auto w=rule.weights(field,geometry,1e-9,1e-9);
            const double fraction=tensor ? .5 : (tet ? .875 : .75);
            const double section=tensor ? 1 : (tet ? .125 : .5);
            close(sum(w.positive),det*measure*fraction);
            close(sum(w.negative),det*measure*(1-fraction));
            close(sum(w.interface),det/2*section);
            for (unsigned i=0;i<g.size();++i) close(w.positive[i]+w.negative[i],g[i].weight*det);
            check(!w.warnings,"Unexpected tolerance warning.");
        }
    }
}

void nearly_affine_geometry() {
    const auto shape=Element::hexahedron;
    const auto gaussPoints=gauss(shape,2);
    const Rule rule(shape,2,gaussPoints);
    for (double curvature : {0.0,std::ldexp(1.0,-40)}) {
        auto nodes=reference_nodes(shape,8);
        for (auto& point : nodes) {
            const auto [u,v,w]=point;
            point={2*u+v+curvature*u*v,u+2*v,w};
        }
        const auto weights=rule.weights(std::vector<double>(8,1.0),nodes);
        for (std::size_t q=0; q<gaussPoints.size(); ++q) {
            const auto& point=gaussPoints[q];
            const double det=3+curvature*(2*point.coordinate[1]-point.coordinate[0]);
            check(std::abs(weights.positive[q]/point.weight-det)<2e-15,"Incorrect affine or weakly curved Jacobian.");
        }
    }
}

void custom_rule() {
    const auto quad=Element::quadrilateral;
    auto g=gauss(quad,1);
    // A nonminimal, non-tensor user ordering, including a repeated point.
    g[0].weight/=2;
    g.push_back(g[0]);
    auto reversed=g;
    std::reverse(reversed.begin(),reversed.end());
    Rule forward(quad,1,g), backward(quad,1,reversed);
    const auto coords=reference_nodes(quad,9);
    std::vector<double> field;
    for (const auto& p:coords) field.push_back(.7-p[0]);
    const auto a=forward.weights(field,coords), b=backward.weights(field,coords);
    for (unsigned i=0;i<g.size();++i) {
        close(a.positive[i],b.positive[g.size()-1-i]);
        close(a.interface[i],b.interface[g.size()-1-i]);
    }
    for (double sign:{-1.,1.}) {
        const auto w=forward.weights(std::vector<double>(4,sign),coords);
        for (unsigned i=0;i<g.size();++i) {
            close(w.positive[i],sign>0 ? g[i].weight : 0);
            close(w.negative[i],sign<0 ? g[i].weight : 0);
            close(w.interface[i],0);
        }
    }
    invalid([&]{forward.weights({0,0,0,0},coords);});
    invalid([&]{forward.weights(field,{});});
    invalid([&]{forward.weights({1,2},coords);});
    invalid([&]{forward.weights(field,coords,0,1e-6);});
    invalid([&]{auto bad=coords; for (auto& p:bad) p[1]=-p[1]; forward.weights(field,bad);});
    invalid([&]{auto bad=coords; bad[0][0]=std::numeric_limits<double>::infinity(); forward.weights(field,bad);});
    invalid([&]{Rule bad(quad,1,{{{.5,.5,0},1}});});
    invalid([&]{Rule bad(quad,1,g,{16,15,15,15});});
    invalid([&]{Rule bad(quad,19,g);});
    // Highest order addressable by the original FEMuS Gaussian tables.
    Rule high(quad,18,gauss(quad,18));
    const auto highWeights=high.weights(field,coords);
    close(sum(highWeights.positive),.7);
    close(sum(highWeights.interface),1.);
}
}
int main() {
    using namespace levelset_quadrature;
    custom_rule();
    nearly_affine_geometry();
    family(Element::triangle,3,6,7,2);
    family(Element::quadrilateral,4,8,9,2);
    family(Element::tetrahedron,4,10,15,3);
    family(Element::wedge,6,15,21,3);
    family(Element::hexahedron,8,20,27,3);
    std::cout<<"Public rule order, sign, metric, 45 field/geometry combinations and input checks passed.\n";
}
