// Finite part of the local classification in notes/edge-local-global.md.
// g++ -O3 -std=c++20 code/edge_local.cpp -o edge_local && ./edge_local
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error Assertions must be enabled
#endif

bool prime(int x) {
    for (int i=2; i*i<=x; ++i) if (x%i==0) return false;
    return x>1;
}

int main() {
    int total=0, octic=0, singular=0;
    int counts[2]={}, primes[2]={}, single[2]={};
    for (int p=3; p<=10000; p+=2) {
        if (!prime(p) || (p%8!=1 && p%8!=7)) continue;
        std::vector<bool> sq(p);
        for (int t=0; t<p; ++t) sq[t*t%p]=true;
        int below[2]={};
        for (int r=0; r<p; ++r) {
            int u=r*r%p, n=(u+1)%p;
            if (sq[n]) continue;    // Includes n=0. These cases have direct local proofs.
            ++total;
            assert(r!=0 && u!=1 && n!=0);
            int v=u*u%p;
            bool collision=(v*v+14*v+1)%p==0;
            octic+=collision;
            int c=n*((p+1)/2)%p;
            assert(!sq[c]);         // Excludes infinity, t=0.
            bool point[2]={}, smooth[2]={}, unit[2]={};
            for (int t=1; t<p; ++t) {
                int w=t*t%p, h=c*(w+1)%p, d=2*r*t%p;
                std::array<int,5> f{(u+w)%p,(u*w+1)%p,h,(h+d)%p,(h+p-d)%p};
                if (!sq[f[0]] || !sq[f[1]] || !sq[f[2]]) continue;
                int z=(f[0]==0)+(f[1]==0)+(f[2]==0);
                point[0]=true;
                smooth[0]|=z<=1;
                unit[0]|=z==0;
                if (!sq[f[3]] || !sq[f[4]]) continue;
                z+=(f[3]==0)+(f[4]==0);
                assert(z<=1 || collision);
                if (z>1) ++singular;
                point[1]=true;
                smooth[1]|=z<=1;
                unit[1]|=z==0;
                if (unit[1]) break; // Gives a unit witness for both.
            }
            for (int i=0; i<2; ++i) {
                assert(point[i]==smooth[i]);
                single[i]+=smooth[i]&&!unit[i];
                if (!point[i]) {
                    ++below[i];
                    std::cout<<(i?"full ":"diag ")<<p<<" "<<r<<"\n";
                }
            }
        }
        for (int i=0; i<2; ++i) {
            primes[i]+=below[i]!=0;
            counts[i]+=below[i];
        }
    }
    std::cout<<"classes tested "<<total<<" on octic "<<octic
             <<" singular witnesses seen "<<singular<<"\n";
    for (int i=0; i<2; ++i)
        std::cout<<(i?"full":"diag")<<" primes "<<primes[i]<<" forbidden "<<counts[i]
                 <<" only one-zero witnesses "<<single[i]<<"\n";
}
