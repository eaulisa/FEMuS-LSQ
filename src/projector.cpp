#include "projector.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

namespace levelset_quadrature::detail {
namespace {
using Poly = std::map<Index,long double>;
const Index zero{};
const Poly one{{zero,1}};

Poly multiply(const Poly& a, const Poly& b) {
    Poly product;
    for (const auto& [i,x] : a)
        for (const auto& [j,y] : b)
            product[{i[0]+j[0], i[1]+j[1], i[2]+j[2]}] += x*y;
    return product;
}

// The homogeneous factor S^n P_n^(alpha,0)(2*x/S-1) stays polynomial at S=0.
// S = 1 - sum of the subsequent simplex coordinates.
struct Factor {
    unsigned axis, end, n, alpha;

    long double value(const Point& point) const {
        long double s=1;
        for (unsigned d=axis+1; d<end; ++d) s-=point[d];
        const long double t=2*static_cast<long double>(point[axis])-s;
        if (n==0) return 1;
        const long double a=alpha;
        long double previous=1, current=((a+2)*t+a*s)/2;
        for (unsigned k=2; k<=n; ++k) {
            const long double b=2*k+a;
            const long double next=((b-1)*(b*(b-2)*t+a*a*s)*current
                       -2*(k+a-1)*(k-1)*b*s*s*previous)/(2*k*(k+a)*(b-2));
            previous=current;
            current=next;
        }
        return current;
    }

    Poly polynomial() const {
        Poly s=one;
        for (unsigned d=axis+1; d<end; ++d) {
            Index index{};
            index[d]=1;
            s[index]=-1;
        }
        // Homogeneous shifted-Jacobi binomial expansion, in descending x power.
        std::vector<Poly> powers(n+1,one);
        for (unsigned k=1; k<=n; ++k) powers[k]=multiply(powers[k-1],s);
        Poly result;
        long double coefficient=n%2 ? -1 : 1;
        for (unsigned j=0; j<=n; ++j) {
            for (const auto& [index,v] : powers[n-j]) {
                Index target=index;
                target[axis]+=j;
                result[target]+=coefficient*v;
            }
            coefficient *= -static_cast<long double>(n-j)*(n+alpha+j+1)/((j+1)*(j+1));
        }
        return result;
    }
};

std::vector<Index> indices(unsigned dim, unsigned degree) {
    std::vector<Index> result;
    for (unsigned n=0; n<=degree; ++n)
        for (int i=n; i>=0; --i)
            for (int j=n-i; j>=0; --j) {
                const unsigned k=n-i-j;
                if (dim==3 || k==0) result.push_back({unsigned(i),unsigned(j),k});
            }
    return result;
}
}

Projector::Projector(Element shape,unsigned degree,const std::vector<GaussPoint>& rule) {
    const unsigned dim=(shape==Element::triangle || shape==Element::quadrilateral) ? 2 : 3;
    unsigned simplex=0;
    if (shape==Element::triangle || shape==Element::wedge) simplex=2;
    if (shape==Element::tetrahedron) simplex=3;
    if (degree<1 || degree>18) throw std::invalid_argument("Supported moment degrees are 1 through 18.");
    if (rule.empty()) throw std::invalid_argument("The Gauss rule is empty.");
    for (const auto& point : rule) {
        if (!std::isfinite(point.weight)) throw std::invalid_argument("Nonfinite reference weight.");
        for (unsigned d=0; d<dim; ++d)
            if (!std::isfinite(point.coordinate[d])) throw std::invalid_argument("Nonfinite Gauss coordinate.");
    }
    const auto powers=indices(dim,degree);
    std::map<Index,std::size_t> number;
    for (std::size_t i=0;i<powers.size();++i) number[powers[i]]=i;
    values_.resize(rule.size());
    const long double measure=simplex==3 ? 1.L/6 : (simplex==2 ? .5L : 1.L);
    // The continuous Gram inverse in an orthogonal Jacobi product basis.
    // Test exactness on this same basis through 2m, including the constant.
    for (const Index& index : indices(dim,2*degree)) {
        const bool retain=number.count(index)!=0;
        std::vector<Factor> factors;
        long double inverseNorm=1;
        unsigned lowerDegree=0;
        Poly poly=one;
        for (unsigned d=0; d<dim; ++d) {
            const unsigned alpha=d<simplex ? 2*lowerDegree+d : 0;
            Factor factor{d,simplex,index[d],alpha};
            factors.push_back(factor);
            inverseNorm*=2*index[d]+alpha+1;
            lowerDegree+=index[d];
            if (retain) poly=multiply(poly,factor.polynomial());
        }
        if (retain) {
            expansion_.emplace_back();
            for (const auto& [i,c] : poly)
                if (c!=0) expansion_.back().emplace_back(number.at(i),c);
        }
        long double integral=0, magnitude=0;
        for (std::size_t i=0; i<rule.size(); ++i) {
            long double v=rule[i].weight;
            for (const Factor& factor : factors) v*=factor.value(rule[i].coordinate);
            integral+=v;
            magnitude+=std::abs(v);
            if (retain) values_[i].push_back(v*inverseNorm);
        }
        const long double exact=index==zero ? measure : 0;
        if (!std::isfinite(integral) || std::abs(integral-exact)>2e-12L*(measure+magnitude))
            throw std::invalid_argument("Gauss coordinates/weights fail reference exactness through degree 2m.");
    }
}

std::vector<long double> Projector::apply(const std::vector<long double>& moments,
                                         std::size_t offset) const {
    if (offset>moments.size() || size()>moments.size()-offset) throw std::logic_error("Moment count mismatch.");
    std::vector<long double> modal(size(),0);
    for (std::size_t i=0;i<size();++i) {
        long double correction=0;
        for (const auto& [j,c] : expansion_[i]) {
            const long double add=c*moments[offset+j]-correction;
            const long double next=modal[i]+add;
            correction=(next-modal[i])-add;
            modal[i]=next;
        }
    }
    std::vector<long double> result(values_.size());
    for (std::size_t i=0; i<result.size(); ++i)
        for (std::size_t j=0; j<size(); ++j) result[i]+=values_[i][j]*modal[j];
    return result;
}
}
