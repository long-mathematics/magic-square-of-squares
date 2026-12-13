// Count edge combinations using the Burnside count for pairs and the
// exact weight of each tail. Include and separately tabulate repeated bases.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iostream>
#include <numeric>
#include <vector>
#include <string>
#include <cstdint>
#ifdef NDEBUG
#error assertions required
#endif
using namespace std;
using I=long long;
using W=__int128_t;
struct F {int q,p,k;bool flexible;};
struct Acc {
    I q=0,work=0,bad=0,duplicates=0,maximum=0;
    Acc&operator+=(const Acc &a){
        q+=a.q;work+=a.work;bad+=a.bad;duplicates+=a.duplicates;
        maximum=max(maximum,a.maximum);return *this;
    }
};
int main(int argc,char**argv) {
    I B=stoll(argv[1]),L=argc>2?stoll(argv[2]):1;
    assert(1<=L && L<=B && B<=10000000000000000LL);
    int J=(int)sqrt(2.L*B)+1;
    vector<F> factors;
    vector<int> primes;
    vector<bool> mark(J+1);
    for(int i=2;i<=J;i++){
        if(mark[i])continue;
        for(int k=i+i;k<=J;k+=i)mark[k]=true;
        if(i%4==1)primes.push_back(i);
    }
    for(int p:primes)for(I k=1,d=p;d<=J;k++,d*=p)
        factors.push_back({int(d),p,int(k),W(p)*p*p<=2*B && p%8==1});
    sort(factors.begin(),factors.end(),[](auto&a,auto&b){return a.q<b.q;});
    vector<int> q;vector<array<int,3>> counts(1);
    for(auto u:factors){
        q.push_back(u.q);
        auto a=counts.back();
        ++a[0];if(u.flexible){++a[1];a[2]+=u.k-1;}
        counts.push_back(a);
    }
    int n=factors.size();
    Acc total[12][3];
    #pragma omp parallel
    {
        Acc part[12][3];
        int selected[10]={};
        auto prefix=[&](auto&&self, int g,int i,I K,I choices,I nonzero)->void {
            const F &f=factors[i];
            selected[g-1]=i;
            K*=f.q;choices*=f.flexible?8*f.k:4;
            nonzero=f.flexible?2*nonzero:0;
            I lower=max((L-1)/K,I(f.q)),upper=min(B/K,2*K-1);
            if(lower<upper) {
                int l=lower==f.q?i+1:upper_bound(q.begin(),q.end(),lower)-q.begin();
                int h=upper_bound(q.begin(),q.end(),upper)-q.begin();
                if(l<h) {
                    I duplicate[3]={};
                    for(int j=0;j<g;j++) {
                        auto t=factors[selected[j]];
                        I power=I(t.q)*t.p;
                        for(int k=t.k+1; power<=upper; ++k,power*=t.p){
                            if(power<=lower)continue;
                            ++duplicate[0];
                            if(t.flexible){++duplicate[1];duplicate[2]+=k-1;}
                        }
                    }
                    // Count ordered raw assignments. Remove the coincidences,
                    // then divide by the sizes of the symmetry orbits.
                    I mult[3]={(choices-(1LL<<g))/2,(choices-nonzero)/2,choices};
                    for(int m=0;m<3;++m){
                        I c=counts[h][m]-counts[l][m],b=duplicate[m],w=mult[m];
                        assert(c>=b);
                        part[g+1][m]+=Acc{c,c*w,b,b*w,c*w};
                    }
                }
            }
            if(W(K)*f.q*f.q>B)return;
            for(int t=i+1;t<n;t++){
                int v=q[t]; if(W(K)*v*v>B)break;
                if(K%factors[t].p)self(self,g+1,t,K,choices,nonzero);
            }
        };
        // Parallelize on the smallest power, with dynamic scheduling.
        #pragma omp for schedule(dynamic,1)
        for(int j=0;j<n;j++){
            I t=q[j];
            if(t*t>B)continue;
            prefix(prefix,1,j,1,1,1);
        }
        #pragma omp critical
        for(int q=2;q<=11;q++)for(int m=0;m<3;m++)total[q][m]+=part[q][m];
    }
    I count=0,work=0,exact=0,dup=0,peak=0;
    for(int g=2;g<=11;g++)for(int m=0;m<3;m++)if(total[g][m].q){
        auto a=total[g][m];
        cout<<"plan "<<g<<" "<<m<<" "<<a.q<<" "<<a.work<<" "<<a.bad<<" "<<a.duplicates<<" "<<a.maximum<<"\n";
        if(m==0)count+=a.q-a.bad;work+=a.work;exact+=a.work-a.duplicates;
        dup+=a.duplicates;peak=max(peak,a.maximum);
    }
    cout<<"centers "<<count<<" all "<<work<<" pairs "<<exact<<" repeated "<<dup<<" max "<<peak<<endl;
}
