// Planar SRW, killed on |(x,y)|_inf=R or on a trap on the positive x-axis.
// Compare three patterns on the same path, including the visit at time zero.
#include <array>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>

struct Case { int radius, edge, repetitions; };
constexpr std::array<Case, 8> cases{{
    {64,8,4096},{256,8,512},{512,100,128},{1024,12,64},
    {2048,900,12},{4096,16,8},{16384,7000,1},{65536,32,1}
}};
struct Stats {
    uint64_t count=0, sum=0, squares=0, tail=0;
    void add(uint64_t visits) {
        ++count; sum+=visits; squares+=visits*visits; tail+=(visits>=8);
    }
};

int main(int argc,char** argv) {
    if (argc!=3) { std::cerr<<"use: killed_walk seconds|batches positive_integer\n";return 1; }
    const std::string mode=argv[1];
    if (mode!="seconds" && mode!="batches") return 1;
    const int limit=std::stoi(argv[2]);
    if(limit<=0) return 1;
    std::mt19937_64 rng(260086);
    uint64_t word=0;
    int remaining=0;
    std::array<std::array<Stats,3>,cases.size()> stats{};
    std::array<uint64_t,cases.size()> steps{};
    std::cout<<"batch\tcase\tradius\tedge\tpattern\ttrials\tsum_visits\tsum_squares\ttail_ge8\tpath_steps\tcpu_s\n";
    const auto start=std::clock();
    for (int batch=1;;++batch) {
        for (size_t i=0;i<cases.size();++i) {
            const auto [radius,edge,repetitions]=cases[i];
            const int mid=edge+4*edge/8;
            for(int trial=0; trial<repetitions; ++trial) {
                int x=0,y=0,visits=1,live=7;
                while(live) {
                    if(!remaining){word=rng(); remaining=32;}
                    switch(word&3){case 0:++x;break;case 1:--x;break;case 2:++y;break;default:--y;}
                    word>>=2;--remaining;++steps[i];
                    if(std::abs(x)==radius || std::abs(y)==radius) break;
                    if(y) continue;
                    if(!x){++visits;continue;}
                    if(x<=edge || x>2*edge) continue;
                    int newly=0;
                    if(x==mid) newly|=1;
                    if(std::abs(x-mid)<=3) newly|=2;
                    if (live&4) for(int j=1;j<=7;++j) if(x==edge+j*edge/8) newly|=4;
                    newly&=live;
                    for(int j=0;j<3;++j) if(newly&(1<<j)) stats[i][j].add(visits);
                    live&=~newly;
                }
                for(int j=0;j<3;++j) if(live&(1<<j)) stats[i][j].add(visits);
            }
            double cpu=double(std::clock()-start)/CLOCKS_PER_SEC;
            for(int j=0;j<3;++j) {
                const auto s=stats[i][j];
                std::cout<<batch<<'\t'<<i<<'\t'<<radius<<'\t'<<edge<<'\t'<<j<<'\t'
                         <<s.count<<'\t'<<s.sum<<'\t'<<s.squares<<'\t'<<s.tail<<'\t'
                         <<steps[i]<<'\t'<<std::fixed<<std::setprecision(3)<<cpu<<'\n';
            }
            std::cout.flush();
        }
        if ((mode=="batches" && batch>=limit) ||
            (mode=="seconds" && double(std::clock()-start)/CLOCKS_PER_SEC>=limit)) break;
    }
}
