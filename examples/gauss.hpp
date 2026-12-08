#pragma once
#include "levelset_quadrature/quadrature.hpp"
#include <cmath>
#include <stdexcept>

// Example-side Gaussian rule generator. An application can supply its own rule.
namespace examples {
using namespace levelset_quadrature;
// Regular 3/7 and tangent 7/15 pairs from the ex44_test launcher.
inline constexpr OuterRules paper_rules{7,15,7,15};
inline const long double pi=std::acos(-1.L);

struct Node { long double x,w; };
inline std::vector<Node> legendre(unsigned n) {
    std::vector<Node> rule(n);
    for (unsigned i=0; i<(n+1)/2; ++i) {
        long double x=std::cos(pi*(i+.75L)/(n+.5L)), derivative=0;
        for (int step=0; step<32; ++step) {
            long double a=1,b=x;
            for (unsigned k=2; k<=n; ++k) {
                const long double c=((2*k-1)*x*b-(k-1)*a)/k;
                a=b; b=c;
            }
            derivative=n*(a-x*b)/(1-x*x);
            const long double next=x-b/derivative;
            if (std::abs(next-x)<=2e-19L || next==x) break;
            x=next;
        }
        const long double weight=1/((1-x*x)*derivative*derivative);
        rule[i]={(1-x)/2,weight};
        rule[n-1-i]={(1+x)/2,weight};
    }
    return rule;
}

inline std::vector<GaussPoint> gauss(Element e,unsigned m) {
    const bool planar=e==Element::triangle || e==Element::quadrilateral;
    const bool simplex=e==Element::triangle || e==Element::wedge || e==Element::tetrahedron;
    const auto u=legendre(m+1), v=legendre(m+1);
    const auto w=planar ? std::vector<Node>{{0,1}} : legendre(m+1+(e==Element::tetrahedron));
    std::vector<GaussPoint> rule;
    for (const auto a:u) for (const auto b:v) for (const auto c:w) {
        const long double scale=e==Element::tetrahedron ? 1-c.x : 1;
        const long double base=simplex ? 1-b.x : 1;
        rule.push_back({{double(a.x*base*scale),double(b.x*scale),double(c.x)},
                        double(a.w*b.w*c.w*base*scale*scale)});
    }
    return rule;
}
}
