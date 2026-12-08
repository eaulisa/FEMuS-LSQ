#include "levelset_quadrature/quadrature.hpp"
#include "native_kernel.hpp"
#include "projector.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>

using namespace levelset_quadrature;
namespace moments=native::FELevelSetMoments;
using Components=std::array<std::vector<long double>,5>;
using Geometry=std::vector<std::vector<double>>;
using Row=std::array<long double,5>;

namespace {
void require(bool ok,const std::string& message) { if (!ok) throw std::runtime_error(message); }

std::ifstream open(const std::string& dir,const std::string& name) {
    std::ifstream in(dir+"/"+name);
    require(bool(in),"Could not open "+name);
    return in;
}
std::vector<GaussPoint> gauss(const std::string& dir) {
    auto in=open(dir,"hex_gauss_degree10.txt");
    std::vector<GaussPoint> points;
    double x,y,z,w;
    while (in>>x>>y>>z>>w)
        points.push_back({{(1+x)/2,(1+y)/2,(1+z)/2},w/8});
    require(in.eof() && points.size()==216,"Invalid FEMuS reference rule");
    return points;
}
void header(std::istream& in,const std::string& tag,int id) {
    std::string text;
    int found;
    require(bool(in>>text>>found) && text==tag && id==found,"Fixture ID mismatch");
}
std::vector<Row> read_rows(std::istream& in) {
    std::vector<Row> rows(56);
    for (auto& row:rows) for (auto& x:row) require(bool(in>>x) && std::isfinite(x),"Invalid reference moment");
    return rows;
}

// Replay the upstream two- and five-component diagnostics. These densities use
// a different normalization from physical dS. Keep them in the regression suite.
Components replay(const native::CutFemLevelSetData& data,const Geometry& geometry,
                  const detail::Projector& projector,bool normals) {
    Components result;
    moments::PreparedMomentWorkspace workspace;
    moments::SharedSurfaceSlices shared;
    shared.surfaceBlocks=normals ? 30U : 2U;
    for (int component=-1; component<(normals ? 3 : 0); ++component) {
        const bool tangent=component<0;
        std::vector<long double> raw,errors;
        moments::IntegrateSpatial(data,5,tangent ? 1e-8/64 : 1e-8,1e-8,tangent,
                                  &geometry,0,0,{},tangent,component,tangent,workspace,raw,errors,&shared);
        if (tangent) result[0]=projector.apply(raw);
        result[component+2]=projector.apply(raw,56);
        if (tangent) for (auto& x:result[1]) x*=8;
        shared.surfaceBlocks &= ~(1U<<(component+2));
    }
    return result;
}
long double affine_det(const std::vector<Point>& x) {
    long double a[3][3];
    for (int d=0;d<3;++d) for (int j=0;j<3;++j)
        a[d][j]=static_cast<long double>(x[std::array<int,3>{1,3,4}[j]][d])-x[0][d];
    return a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])
          -a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])
          +a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]);
}
}

int main(int argc,char** argv) {
    require(argc==4,"Usage: lsq_replay DATA_DIR 8|20|27 physical|strict");
    const std::string mode=argv[3];
    require(mode=="physical" || mode=="strict","Unknown replay mode");
    const bool strict=mode=="strict";
    const std::string dir=argv[1], family=argv[2];
    const auto nodes=std::stoul(family);
    require(nodes==8 || nodes==20 || nodes==27,"Invalid fixture family");
    const auto points=gauss(dir);
    const auto hex=Element::hexahedron;
    Rule publicRule(hex,5,points);
    detail::Projector projector(hex,5,points);
    std::vector<std::vector<long double>> monomials;
    for (int n=0;n<=5;++n) for (int i=n;i>=0;--i) for (int j=n-i;j>=0;--j) {
        monomials.emplace_back();
        for (auto p:points) {
            const auto& u=p.coordinate;
            monomials.back().push_back(std::pow((long double)u[0],i)*std::pow((long double)u[1],j)
                                      *std::pow((long double)u[2],n-i-j));
        }
    }
    auto cells=open(dir,"hex27_degree5.txt");
    auto oracle=open(dir,"hex"+family+"_physical.txt");
    std::ifstream reduced;
    if (nodes!=27) reduced=open(dir,"hex"+family+"_degree5_moments.txt");
    std::string text;
    std::set<int> ids;
    int id=0;
    bool success=true;
    std::cout<<std::setprecision(12)<<"nodes,element,worst_mixed_moment,relative_tangent,normalized_point_volume,normalized_point_surface,shared_weight_difference,public_warnings,diagnostic_warnings,retry_12972\n";
    while (cells>>text>>id) {
        require(text=="HEX27" && ids.insert(id).second,"Invalid cell header");
        Geometry geometry(3,std::vector<double>(27));
        std::vector<double> psi(27);
        std::vector<Point> x(27);
        for (unsigned i=0;i<27;++i) {
            require(bool(cells>>psi[i]>>x[i][0]>>x[i][1]>>x[i][2]),"Invalid cell node");
            for (unsigned d=0;d<3;++d) geometry[d][i]=x[i][d];
        }
        require(bool(cells>>text) && text=="MOMENTS","Missing moments");
        auto expected=read_rows(cells);
        if (nodes!=27) { header(reduced,"HEX"+family,id); expected=read_rows(reduced); }
        psi.resize(nodes);
        const auto physical=publicRule.weights(psi,x,1e-8,1e-8);
        long double worst=0,relativeTangent=0,sharedDiff=0;
        bool retry=false;
        unsigned long long warnings=0;
        if (strict) {
            const auto before=moments::QuadratureWarningCount();
            const native::CutFemLevelSetData data(native::HEX,psi);
            const auto retries=moments::OuterIntervalQuadrature::Statistics(3).predictedBudgetRetries;
            const auto five=replay(data,geometry,projector,true);
            retry=moments::OuterIntervalQuadrature::Statistics(3).predictedBudgetRetries>retries;
            const auto two=replay(data,geometry,projector,false);
            warnings=moments::QuadratureWarningCount()-before;
            for (unsigned c=0;c<2;++c) for (unsigned gp=0;gp<points.size();++gp)
                sharedDiff=std::max(sharedDiff,std::abs(two[c][gp]-five[c][gp]));
            for (unsigned m=0;m<56;++m) for (unsigned c=0;c<5;++c) {
                long double value=0;
                for (std::size_t gp=0;gp<points.size();++gp) value+=monomials[m][gp]*five[c][gp];
                const long double ref=expected[m][c],error=std::abs(value-ref);
                require(std::isfinite(error),"Nonfinite moment");
                worst=std::max(worst,c==0 ? error : error/(1+std::abs(ref)));
                if (c==1 && error!=0) relativeTangent=std::max(relativeTangent,error/std::abs(ref));
            }
        }
        long double volumeDiff=0,surfaceDiff=0;
        const long double det=affine_det(x);
        require(det>0,"Invalid fixture map");
        int oracleId;
        require(bool(oracle>>oracleId) && oracleId==id,"Physical oracle cell mismatch");
        for (unsigned i=0;i<points.size();++i) {
            long double vol,surf;
            require(bool(oracle>>vol>>surf),"Missing upstream point weights");
            const long double w=points[i].weight;
            volumeDiff=std::max(volumeDiff,std::abs(physical.positive[i]/(w*det)-vol));
            // FEMuS physical surface corrections multiply a weight on [-1,1]^3.
            surfaceDiff=std::max(surfaceDiff,std::abs(physical.interface[i]/w-8*surf)/std::pow(det,2.L/3));
        }
        const bool checkRetry=strict && nodes==27 && id==12972;
        std::cout<<nodes<<','<<id<<','<<worst<<','<<relativeTangent<<','<<volumeDiff<<','<<surfaceDiff<<','<<sharedDiff<<','<<physical.warnings<<','<<warnings<<','<<(checkRetry ? int(retry) : -1)<<std::endl;
        success=success && physical.warnings==0 && worst<=1e-8L && relativeTangent<=1e-8L && volumeDiff<=1e-11L
                && surfaceDiff<=1e-11L && sharedDiff==0 && !warnings && (!checkRetry || retry);
    }
    require(ids.size()==49 && cells.eof() && !(oracle>>text) && (nodes==27 || !(reduced>>text)),"Incomplete or extra fixture data");
    return success ? 0 : 1;
}
