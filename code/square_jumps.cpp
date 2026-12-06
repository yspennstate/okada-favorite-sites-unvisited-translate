// Skip a centered square only when its interior is free of observation sites.
// Its exit side is uniform. The transverse exit coordinate has the sine-series
// Dirichlet law tabulated below, independently of the killed-Green calculation.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

class ExitTables {
public:
    static constexpr int max_level=18;
    std::array<std::vector<double>,max_level+1> cdf;
    double max_normalization_error=0;
    ExitTables() {
        const double pi=std::acos(-1.);
        for(int level=0;level<=max_level;++level){
            const int side=1<<level;
            std::vector<double> frequencies, weights;
            for(int k=1;k<2*side && k<=65;k+=2){
                double theta=pi*k/(2*side);
                double t=2*std::asinh(std::sin(theta/2));
                frequencies.push_back(theta);
                weights.push_back(2./(side*std::cosh(side*t)));
            }
            double total=0, compensation=0;
            auto& table=cdf[level];
            table.reserve(side);
            for(int j=0;j<side;++j){
                double p=0;
                for(size_t k=0;k<weights.size();++k) p+=weights[k]*std::cos(j*frequencies[k]);
                p*=j==0?1:2;
                if(!(p>0)) throw std::runtime_error("nonpositive harmonic mass");
                const double increment=p-compensation;
                const double next=total+increment;
                compensation=(next-total)-increment;
                total=next;
                table.push_back(total);
            }
            max_normalization_error=std::max(max_normalization_error,std::abs(total-1));
            for(auto& v:table) v/=total;
        }
    }
    void advance(int& x, int& y, int distance, std::mt19937_64& rng) const {
        int level=std::min(max_level,31-__builtin_clz(static_cast<unsigned>(std::max(1,distance))));
        const auto& table=cdf[level];
        const double u=(rng()>>11)*0x1.0p-53;
        const unsigned choice=rng()&7u;
        int transverse=static_cast<int>(std::upper_bound(table.begin(),table.end(),u)-table.begin());
        int axial=1<<level;
        if(choice&1) transverse=-transverse;
        if(choice&2) axial=-axial;
        if(choice&4){x+=transverse; y+=axial;} else {x+=axial; y+=transverse;}
    }
};

struct Test { const char* name; int radius; std::vector<int> traps; };

int main() {
    ExitTables tables;
    std::mt19937_64 rng(26008607);
    const std::vector<Test> tests{
        {"single65k",65536,{48}},
        {"cluster65k",65536,{45,46,47,48,49,50,51}},
        {"spread65k",65536,{36,40,44,48,52,56,60}},
        {"near2m",2097152,{2}},
        {"far2m",2097152,{1048576}}
    };
    std::cout<<"case\tradius\ttrials\tsum_visits\tsum_squares\ttail_ge8\tjumps\tmax_norm_error\n";
    for(const auto& test:tests){
        uint64_t sum=0, squares=0, tail=0, jumps=0;
        constexpr int samples=20000;
        for(int i=0;i<samples;++i){
            int x=0,y=0,visits=1;
            while(true){
                int boundary=test.radius-std::max(std::abs(x),std::abs(y));
                int d=std::min(boundary,std::max(std::abs(x),std::abs(y)));
                for(int h:test.traps) d=std::min(d,std::max(std::abs(x-h),std::abs(y)));
                tables.advance(x,y,d,rng);
                ++jumps;
                if(std::max(std::abs(x),std::abs(y))>=test.radius) break;
                if(y!=0) continue;
                if(x==0) {++visits;continue;}
                if(std::find(test.traps.begin(),test.traps.end(),x)!=test.traps.end()) break;
            }
            sum+=visits; squares+=uint64_t(visits)*visits; tail+=(visits>=8);
        }
        std::cout<<test.name<<'\t'<<test.radius<<'\t'<<samples<<'\t'<<sum<<'\t'<<squares<<'\t'
                 <<tail<<'\t'<<jumps<<'\t'<<std::setprecision(8)<<tables.max_normalization_error<<std::endl;
    }
}
