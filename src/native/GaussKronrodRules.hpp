#ifndef FEMUS_GAUSS_KRONROD_RULES_HPP
#define FEMUS_GAUSS_KRONROD_RULES_HPP

#include <array>
#include "KronrodTables.hpp"
#include <stdexcept>
#include <string>

namespace FELevelSetMoments {

struct GaussKronrodRule {
  unsigned gauss = 0;
  unsigned kronrod = 0;
  unsigned index = 0;
  unsigned size = 0;
  const long double* nodes = nullptr;
  const long double* weights = nullptr;
  const long double* gaussWeights = nullptr;
  const char* name = nullptr;
};

class GaussKronrodRules {
public:
  static const std::array<GaussKronrodRule,15>& All() {
    using namespace kronrod_tables;
    static const std::array<GaussKronrodRule,15> rules = {{
      {1, 3, 0, 2, node3, kweight3, gweight3, "1/3"},
      {2, 5, 1, 3, node5, kweight5, gweight5, "2/5"},
      {3, 7, 2, 4, node7, kweight7, gweight7, "3/7"},
      {4, 9, 3, 5, node9, kweight9, gweight9, "4/9"},
      {5, 11, 4, 6, node11, kweight11, gweight11, "5/11"},
      {6, 13, 5, 7, node13, kweight13, gweight13, "6/13"},
      {7, 15, 6, 8, node15, kweight15, gweight15, "7/15"},
      {8, 17, 7, 9, node17, kweight17, gweight17, "8/17"},
      {9, 19, 8, 10, node19, kweight19, gweight19, "9/19"},
      {10, 21, 9, 11, node21, kweight21, gweight21, "10/21"},
      {11, 23, 10, 12, node23, kweight23, gweight23, "11/23"},
      {12, 25, 11, 13, node25, kweight25, gweight25, "12/25"},
      {13, 27, 12, 14, node27, kweight27, gweight27, "13/27"},
      {14, 29, 13, 15, node29, kweight29, gweight29, "14/29"},
      {15, 31, 14, 16, node31, kweight31, gweight31, "15/31"},
    }};
    return rules;
  }

  static unsigned Index(unsigned kronrod) {
    if(kronrod >= 3 && kronrod <= 31 && kronrod%2U != 0) return (kronrod-3U)/2U;
    throw std::invalid_argument("A Gauss-Kronrod rule must be G_n/K_(2n+1) for n=1,...,15 (odd Kronrod order 3,...,31).");
  }

  static const GaussKronrodRule& Get(unsigned kronrod) {
    return All()[Index(kronrod)];
  }

  static unsigned Parse(const std::string& pair) {
    for(unsigned i = 0; i < All().size(); ++i) {
      const std::string slash = All()[i].name;
      std::string dash = slash;
      dash[dash.find('/')] = '-';
      if(pair == slash || pair == dash) return All()[i].kronrod;
    }
    throw std::invalid_argument("Invalid Gauss-Kronrod pair: "+pair+"; expected n/(2n+1) for n=1,...,15.");
  }

  static bool IsOption(const std::string& option) {
    return option == "--gk-regular-2d" || option == "--gk-tangent-2d" || option == "--gk-regular-3d" || option == "--gk-tangent-3d";
  }

  static const char* Help() {
    return "  --gk-regular-2d PAIR         2D regular intervals (default 7/15)\n  --gk-tangent-2d PAIR         2D vertical-tangent intervals (default 7/15)\n  --gk-regular-3d PAIR         3D regular intervals (default 7/15)\n  --gk-tangent-3d PAIR         3D vertical-tangent intervals (default 7/15)\n  PAIR: n/(2n+1), n=1,...,15 (1/3, 2/5, ..., 15/31); dash notation is also accepted.\n";
  }
};

struct OuterQuadratureRules {
  unsigned regular2D = 15;
  unsigned tangent2D = 15;
  unsigned regular3D = 15;
  unsigned tangent3D = 15;
  unsigned initialEndpointPanels2D = 4;

  void Validate() const {
    GaussKronrodRules::Index(regular2D);
    GaussKronrodRules::Index(tangent2D);
    GaussKronrodRules::Index(regular3D);
    GaussKronrodRules::Index(tangent3D);
    if(initialEndpointPanels2D != 1 && initialEndpointPanels2D != 2 && initialEndpointPanels2D != 4) throw std::invalid_argument("The 2D endpoint start must have 1, 2 or 4 panels.");
  }

  bool SameAs(const OuterQuadratureRules& other) const {
    return regular2D == other.regular2D && tangent2D == other.tangent2D && regular3D == other.regular3D && tangent3D == other.tangent3D && initialEndpointPanels2D == other.initialEndpointPanels2D;
  }

  unsigned Select(unsigned dimension, bool tangent) const {
    if(dimension == 2) return tangent ? tangent2D : regular2D;
    if(dimension == 3) return tangent ? tangent3D : regular3D;
    throw std::invalid_argument("Outer Gauss-Kronrod rules require dimension 2 or 3.");
  }

  void SetOption(const std::string& option, const std::string& pair) {
    const unsigned rule = GaussKronrodRules::Parse(pair);
    if(option == "--gk-regular-2d") regular2D = rule;
    else if(option == "--gk-tangent-2d") tangent2D = rule;
    else if(option == "--gk-regular-3d") regular3D = rule;
    else if(option == "--gk-tangent-3d") tangent3D = rule;
    else throw std::invalid_argument("Unknown outer quadrature option: "+option);
  }

  static OuterQuadratureRules ParseArguments(int argc, char** argv) {
    OuterQuadratureRules result;
    for(int i = 1; i < argc; ++i) {
      const std::string option = argv[i];
      if(option.compare(0,5,"--gk-") != 0) continue;
      if(!GaussKronrodRules::IsOption(option)) throw std::invalid_argument("Unknown outer quadrature option: "+option);
      if(i+1 >= argc) throw std::invalid_argument("Missing value for "+option);
      result.SetOption(option,argv[++i]);
    }
    return result;
  }
};

}

#endif
