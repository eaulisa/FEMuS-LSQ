// Compile against the original checkout to regenerate examples/data/femus_gauss.txt.
#include "GaussPoints.hpp"
#include <iomanip>
#include <iostream>

int main() {
    std::cout << std::setprecision(17);
    for (const auto shape : {TRI,QUAD,TET,WEDGE,HEX}) {
        const unsigned dimension=(shape==TRI || shape==QUAD) ? 2 : 3;
        for (unsigned degree=1; degree<=11; ++degree) {
            const bool affine=degree==1 || degree==2 || degree==4;
            const bool curved=degree==dimension || degree==dimension+4 || degree==dimension+8;
            if (!affine && !curved) continue;
            const femus::Gauss rule(shape,2*degree,"legendre");
            std::cout << int(shape) << ' ' << degree << ' ' << rule.GetGaussPointsNumber() << '\n';
            for (unsigned gp=0; gp<rule.GetGaussPointsNumber(); ++gp) {
                for (unsigned d=0; d<dimension; ++d) std::cout << rule.GetGaussCoordinatePointer(d)[gp] << ' ';
                std::cout << rule.GetGaussWeightsPointer()[gp] << '\n';
            }
        }
    }
}
