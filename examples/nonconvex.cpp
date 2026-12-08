#include "paper_gauss.hpp"
#include <iomanip>
#include <iostream>
using namespace examples;

std::array<long double,2> reference(unsigned dim,long double C) {
    // Appendix B, with t=sin(theta). Parameterize one quadrant in 2D,
    // or revolve the upper meridian and reflect it for the 3D surface.
    const long double a=dim==2 ? 8 : 4, chi=C/(a*a);
    const long double scale=(dim==2 ? 1.L : .5L)/std::sqrt(a);
    long double volume=0,surface=0;
    const auto gauss=legendre(64);
    // Resolve the narrow boundary layer at the equator on dyadic panels.
    for (int panel=16;panel>=0;--panel) for (auto q:gauss) {
        const long double right=std::ldexp(pi/2,-panel);
        const long double left=panel==16 ? 0 : right/2;
        const long double theta=left+(right-left)*q.x, s=std::sin(theta), c=std::cos(theta);
        const long double t=1+chi*s*s, radius=scale*c/std::sqrt(t);
        const long double dz=scale*c, dr=-scale*(1+chi)*s/std::pow(t,1.5L);
        const long double w=q.w*(right-left);
        volume+=w*(dim==2 ? 4*radius : 2*pi*radius*radius)*dz;
        surface+=w*(dim==2 ? 4 : 4*pi*radius)*std::hypot(dz,dr);
    }
    return {volume,surface};
}
int main(int argc,char** argv) {
    const PaperGauss base(paper_data(argc,argv));
    std::cout<<std::setprecision(16)<<"element,C,tau,volume,volume_reference,volume_relative_error,surface,surface_reference,surface_relative_error,warnings\n";
    bool ok=true;
    for (unsigned dim:{2U,3U}) {
        const auto e=dim==2 ? Element::quadrilateral : Element::hexahedron;
        auto coords=reference_nodes(e,dim==2 ? 9 : 27);
        for (auto& x:coords) for (unsigned j=0;j<dim;++j) x[j]-=.5;
        Rule rule(e,1,base.get(e,1),paper_rules);
        for (double C:{16,160,1600,16000,160000}) {
            std::vector<double> field;
            for (const auto& x:coords) {
                const double u=x[0]*x[0],v=x[1]*x[1],w=x[2]*x[2];
                field.push_back(dim==2 ? 1-8*(u+v)-C*u*v : 1-16*(u+v+w)-16*C*(u+v)*w);
            }
            const auto ref=reference(dim,C);
            for (double tau:{1e-4,1e-6,1e-8}) {
                const auto weights=rule.weights(field,coords,tau,tau);
                long double v=0,s=0;
                for (double x:weights.positive) v+=x;
                for (double x:weights.interface) s+=x;
                const auto ev=std::abs(v/ref[0]-1), es=std::abs(s/ref[1]-1);
                std::cout<<(dim==2?"QUAD9":"HEX27")<<','<<C<<','<<tau<<','<<v<<','<<ref[0]<<','<<ev<<','<<s<<','<<ref[1]<<','<<es<<','<<weights.warnings<<std::endl;
                ok=ok && std::abs(v-ref[0])<tau*(1+ref[0]) && std::abs(s-ref[1])<tau*(1+ref[1]) && !weights.warnings;
            }
        }
    }
    return ok ? 0 : 1;
}
