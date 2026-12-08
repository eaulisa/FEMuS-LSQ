#include "paper_gauss.hpp"
#include <algorithm>
#include <iomanip>
#include <iostream>
#include <string>

namespace {
using namespace examples;
struct Case { Element shape; const char* name; unsigned nodes,dim; };
const Case cases[]={{Element::triangle,"TRI7",7,2},{Element::quadrilateral,"QUAD9",9,2},
                    {Element::tetrahedron,"TET15",15,3},{Element::wedge,"WEDGE21",21,3},
                    {Element::hexahedron,"HEX27",27,3}};

// Work relative to the ball center until reconstructing physical nodal coordinates.
Point offset(Point u, const Point& c,unsigned d) {
    for (unsigned j=0;j<d;++j) u[j]-=.5+c[j];
    return u;
}
double norm2(Point p,unsigned d) {
    double s=0;
    for (unsigned j=0;j<d;++j) s+=p[j]*p[j];
    return s;
}
Point deform(Point p,unsigned d,double eps) {
    const auto [x,y,z]=p;
    if (d==2) return {x+eps*(x*x-y*y),y+2*eps*x*y,0};
    return {x*(1+2*eps*z),y*(1+2*eps*z),z+eps*(z*z-x*x-y*y)};
}

// Appendix A.6 and A.7 for volume. Evaluate the independent smooth boundary
// parameterization A.10 with 64-point Gauss-Legendre quadrature.
std::array<long double,2> exact(unsigned d,unsigned n,long double r,long double eps) {
    const long double l=2*eps*r, a=l*l;
    const long double v2[]={1+a/2,1+1.5L*a+a*a/8,1+3*a+15*a*a/16+a*a*a/32};
    const long double v3[]={1+a,1+25*a/12+5*a*a/12,1+7*a/2+427*a*a/240+7*a*a*a/48};
    const long double volume=(d==2 ? 2*pi*v2[n] : 4*pi*v3[n])*std::pow(r,2*n+d)/(2*n+d);
    long double surface=0;
    for (auto g:legendre(64)) {
        const long double u=d==2 ? std::cos(2*pi*g.x) : 2*g.x-1;
        const long double H=1+l*u+a/4, A=1+2*l*u+a;
        surface+=g.w*std::pow(H,n)*std::sqrt(A)*(d==2 ? 1 : 1+l*u);
    }
    surface*=(d==2 ? 2*pi : 4*pi)*std::pow(r,2*n+d-1);
    return {volume,surface};
}

bool run(const Case& test,bool curved,unsigned n,const PaperGauss& baseRules) {
    const unsigned d=test.dim;
    Point center{};
    double radius=.25;
    if (test.shape!=Element::quadrilateral && test.shape!=Element::hexahedron) {
        const unsigned base=test.shape==Element::wedge ? 2 : d;
        const double rin=1/(base+std::sqrt(double(base)));
        for (unsigned j=0;j<base;++j) center[j]=-.5+rin;
        radius=rin/2;
    }
    const unsigned m=curved ? d+4*n : std::max(1U,2*n);
    const double eps=curved ? .5 : 0;
    const auto& gaussPoints=baseRules.get(test.shape,m);
    Rule rule(test.shape,m,gaussPoints,paper_rules);
    auto coords=reference_nodes(test.shape,test.nodes);
    std::vector<double> psi;
    for (Point& x:coords) {
        const Point p=offset(x,center,d);
        psi.push_back(radius*radius-norm2(p,d));
        x=deform(p,d,eps);
        for (unsigned j=0;j<d;++j) x[j]+=center[j];
    }
    const auto weights=rule.weights(psi,coords);
    long double vol=0,surf=0;
    for (std::size_t i=0;i<gaussPoints.size();++i) {
        const Point x=deform(offset(gaussPoints[i].coordinate,center,d),d,eps);
        const long double f=std::pow(norm2(x,d),n);
        vol+=f*weights.positive[i];
        surf+=f*weights.interface[i];
    }
    const auto ref=exact(d,n,radius,eps);
    const auto ev=std::abs(vol/ref[0]-1), es=std::abs(surf/ref[1]-1);
    std::cout<<(curved?"curved":"affine")<<','<<test.name<<','<<n+1<<','<<m<<','<<gaussPoints.size()
             <<','<<vol<<','<<ref[0]<<','<<ev<<','<<surf<<','<<ref[1]<<','<<es<<','<<weights.warnings<<std::endl;
    return ev<1e-10L && es<1e-10L && weights.warnings==0;
}
}

int main(int argc,char** argv) {
    const PaperGauss base(paper_data(argc,argv));
    std::cout<<std::setprecision(16)<<"geometry,element,function,m,nqp,volume,volume_reference,volume_relative_error,surface,surface_reference,surface_relative_error,warnings\n";
    bool ok=true;
    for (bool curved:{false,true}) for (const auto& test:cases) for (unsigned n=0;n<3;++n)
        ok=run(test,curved,n,base) && ok;
    return ok ? 0 : 1;
}
