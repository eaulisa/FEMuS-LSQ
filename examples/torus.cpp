#include "paper_gauss.hpp"
#include <algorithm>
#include <iomanip>
#include <iostream>
using namespace examples;

int main(int argc,char** argv) {
    const PaperGauss base(paper_data(argc,argv));
    const auto shape=Element::hexahedron;
    const auto reference=reference_nodes(shape,27);
    const auto& gaussPoints=base.get(shape,1);
    Rule rule(shape,1,gaussPoints,paper_rules);
    const long double exact=2*pi*pi*.2L*.2L;
    // Independent axial-fiber integration of the same interpolated Q2 geometry.
    const unsigned expected_active[]={0,64,256,640,3200,17024};
    const long double q2[]={0,1.0408136490665643L,.7853990345792066L,.7890317460171563L,
                            .7895496873958843L,.7895663510414191L};
    std::cout<<std::setprecision(16)<<"N,h,cells,all_gauss_points,contributing_gauss_points,volume,exact_volume,relative_error,order,independent_q2_volume,warnings\n";
    long double previous=0;
    bool ok=true;
    for (unsigned level=0;level<6;++level) {
        const unsigned n=1U<<level;
        const double h=2.8/n;
        long double volume=0;
        unsigned long long warnings=0, contributing=0;
        for (unsigned i=0;i<n;++i) for (unsigned j=0;j<n;++j) for (unsigned k=0;k<n;++k) {
            std::vector<Point> geometry;
            std::vector<double> field;
            for (const auto& u:reference) {
                const Point x={-1.4+h*(i+u[0]),-1.4+h*(j+u[1]),-1.4+h*(k+u[2])};
                const double radial=std::hypot(x[0],x[1])-1;
                // The FEMuS driver supplies minus Eq. (4.13) so the interior is positive.
                field.push_back(.2*.2-radial*radial-x[2]*x[2]);
                geometry.push_back(x);
            }
            const auto weights=rule.weights(field,geometry);
            warnings+=weights.warnings;
            bool active=false;
            for (double w:weights.positive) { volume+=w; active=active || w!=0; }
            if (active) contributing+=gaussPoints.size();
        }
        const long double error=std::abs(volume/exact-1);
        const auto cells=n*n*n;
        std::cout<<n<<','<<h<<','<<cells<<','<<cells*gaussPoints.size()<<','<<contributing<<','<<volume<<','<<exact<<','<<error<<',';
        if (level) std::cout<<std::log2(previous/error);
        std::cout<<','<<q2[level]<<','<<warnings<<std::endl;
        ok=ok && std::abs(volume-q2[level])<2e-10L && contributing==expected_active[level] && !warnings;
        previous=error;
    }
    return ok ? 0 : 1;
}
