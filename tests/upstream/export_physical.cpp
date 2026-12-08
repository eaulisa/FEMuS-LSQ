// Compile only in an independent checkout of the pinned upstream repository.
// Emit physical correction factors or the input Gaussian rule for a parity check.
#include "CutFemWeight_LS.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc, char** argv) {
    using OriginalRule = CutFemWeight_LS<double,boost::multiprecision::cpp_bin_float_quad>;
    OriginalRule rule(HEX,5,"legendre");
    std::cout << std::setprecision(17);
    if (argc==2 && std::string(argv[1])=="--gauss") {
        for (unsigned gp=0; gp<rule.GetGaussQuadraturePointNumber(); ++gp) {
            for (unsigned d=0;d<3;++d) std::cout << rule.GetGaussCoordinatePointer(d)[gp] << ' ';
            std::cout << rule.GetGaussWeightPointer()[gp] << '\n';
        }
        return 0;
    }
    if (argc!=3) throw std::invalid_argument("Usage: export_physical HEX27_FIXTURE 8|20|27, or --gauss");
    std::ifstream input(argv[1]);
    const unsigned nodes=std::stoul(argv[2]);
    if (!input || (nodes!=8 && nodes!=20 && nodes!=27)) throw std::invalid_argument("Invalid fixture or order.");
    std::string tag;
    unsigned id, count=0;
    while (input>>tag>>id) {
        if (tag!="HEX27") throw std::runtime_error("Missing HEX27 header.");
        std::vector<double> field(27), volume, surface;
        std::vector<std::vector<double>> coordinates(3,std::vector<double>(27));
        for (unsigned j=0;j<27;++j) input >> field[j] >> coordinates[0][j] >> coordinates[1][j] >> coordinates[2][j];
        input >> tag;
        if (tag!="MOMENTS") throw std::runtime_error("Missing reference block.");
        double ignored;
        for (unsigned i=0;i<56*5;++i) {
            if (!(input>>ignored)) throw std::runtime_error("Incomplete reference block.");
        }
        field.resize(nodes);
        const CutFemLevelSetData data(HEX,field);
        rule.GetPhysicalSurfaceWeightsFromLevelSetData(data,coordinates,volume,surface,1e-8,1e-8);
        std::cout << id << '\n';
        for (unsigned i=0;i<volume.size();++i) std::cout << volume[i] << ' ' << surface[i] << '\n';
        ++count;
    }
    if (count!=49) throw std::runtime_error("Expected 49 records.");
}
