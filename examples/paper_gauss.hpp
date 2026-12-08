#pragma once
#include "gauss.hpp"
#include <fstream>
#include <map>
#include <string>

namespace examples {
// Selected base rules used by ex44_test, in the original order and precision.
// This adapter illustrates the change of reference coordinates for a host code.
class PaperGauss {
    std::map<std::pair<Element,unsigned>,std::vector<GaussPoint>> rules_;
public:
    explicit PaperGauss(const std::string& path) {
        std::ifstream in(path);
        if (!in) throw std::runtime_error("Cannot open Gaussian rule file: "+path);
        const Element shapes[]={Element::hexahedron,Element::tetrahedron,Element::wedge,
                                Element::quadrilateral,Element::triangle};
        unsigned id,degree,count;
        while (in>>id>>degree>>count) {
            if (id>=5 || count==0) throw std::runtime_error("Invalid rule header.");
            const Element e=shapes[id];
            const unsigned dim=id<3 ? 3 : 2;
            const bool tensor=e==Element::quadrilateral || e==Element::hexahedron;
            const double scale=tensor ? (1U<<dim) : (e==Element::wedge ? 2 : 1);
            auto& rule=rules_[{e,degree}];
            for (unsigned i=0;i<count;++i) {
                GaussPoint point{};
                for (unsigned d=0;d<dim;++d) {
                    if (!(in>>point.coordinate[d])) throw std::runtime_error("Incomplete Gauss point.");
                    if (tensor || (e==Element::wedge && d==2))
                        point.coordinate[d]=(point.coordinate[d]+1)/2;
                }
                if (!(in>>point.weight)) throw std::runtime_error("Missing Gauss weight.");
                point.weight/=scale;
                rule.push_back(point);
            }
        }
        if (!in.eof()) throw std::runtime_error("Invalid Gaussian rule file.");
    }
    const std::vector<GaussPoint>& get(Element e,unsigned degree) const {
        return rules_.at({e,degree});
    }
};
inline const char* paper_data(int argc,char** argv) {
    if (argc>2) throw std::invalid_argument("Supply at most one path to femus_gauss.txt.");
    return argc==2 ? argv[1] : "examples/data/femus_gauss.txt";
}
}
