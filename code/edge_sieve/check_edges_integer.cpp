// Independent CPU comparison on small intervals. Generate norm e^2 Gaussian
// integers, pair distinct absolute imaginary parts of their squares, and
// check the four possible corners directly. No circle logarithms or masks.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using I=long long;
constexpr int R[]={127,107,103,67,79,83,991,919,823,607,
  907,839,883,463,439,967,571,947,719,727,367,223,487,599,251,211,199,479,751,631,743,271};
struct Gaussian {
    I x,y;
    Gaussian operator*(Gaussian w)const{return {x*w.x-y*w.y,x*w.y+y*w.x};}
    Gaussian conj()const{return {x,-y};}
    I imagSq()const{return 2*x*y;}
};
struct Factor{int power,p,k;vector<Gaussian> parts;};
struct Edge{I offset;int partial;};
int main(int argc,char**argv){
    assert(argc>1);
    I B=stoll(argv[1]),L=argc>2?stoll(argv[2]):1;
    int auxiliary=argc>3?stoi(argv[3]):6;
    assert(1<=L && L<=B && B<=1000000000 && auxiliary>=1 && auxiliary<=32);
    bool timesTwo[32][1024]={};
    for(int j=0;j<auxiliary;j++)for(int a=0;a<R[j];a++)timesTwo[j][(2*a*a)%R[j]]=true;
    int lim=int(sqrt((long double)2*B))+5;
    vector<Factor> factors;
    for(int p=5;p<=lim;p+=4){
        bool ok=true;
        for(int m=2;m*m<=p;m++)if(p%m==0)ok=false;
        if(!ok)continue;
        int a=1,b;
        while(a*a<p){
            b=int(sqrt(double(p-a*a)));
            if(a*a+b*b==p)break;
            a+=2;
        }
        assert(a*a+b*b==p);
        Gaussian pi{a,b};
        for(I d=p,k=1;d<=lim;k++,d*=p){
            Factor f{int(d),p,int(k),{}};
            for(int n=-k;n<=k;n++){
                if(abs(n)<k && (p%8!=1 || I(p)*p*p>2*B))continue;
                Gaussian w{1,0};
                for(int i=0;i<k+n;i++)w=w*pi;
                for(int i=0;i<k-n;i++)w=w*pi.conj();
                assert(w.x*w.x+w.y*w.y==d*d);
                f.parts.push_back(w);
            }
            factors.push_back(f);
        }
    }
    sort(factors.begin(),factors.end(),[](auto&a,auto&b){return a.power>b.power;});
    vector<Edge> edges;vector<Factor*> chosen;
    I centers=0,trials=0,passes=0;
    auto examine=[&](I e) {
        centers++;
        edges.clear();
        auto gen=[&](auto&&self,int j,Gaussian z,int mask)->void{
            if(j==(int)chosen.size()){
                if(z.imagSq()>0)edges.push_back({z.imagSq(),mask});
                return;
            }
            auto&f=*chosen[j];
            for(auto w:f.parts){
                int incomplete=w.x%f.p==0 && w.y%f.p==0;
                self(self,j+1,z*w,(mask<<1)+incomplete);
            }
        };
        gen(gen,0,{1,0},0);
        for(int a=0;a<(int)edges.size();a++)for(int b=0;b<a;b++){
            if(edges[a].partial & edges[b].partial)continue;
            I c=edges[a].offset,d=edges[b].offset;
            assert(c!=d);trials++;
            if(c>d)swap(c,d);
            I z=2*e*e;
            bool pass=true;
            for(int j=0;j<auxiliary && pass;j++){
                int r=R[j];
                pass=timesTwo[j][(z+c+d)%r]&&timesTwo[j][(z-c-d)%r]&&
                    timesTwo[j][(z+c-d)%r]&&timesTwo[j][(z-c+d)%r];
            }
            if(pass){
                ++passes;
                cout<<e<<" "<<c<<" "<<d<<"\n";
            }
        }
    };
    // Start with the largest prime power and append smaller powers.
    auto pick=[&](auto&&self,int pos,I e)->void{
        if(e>=L && chosen.size()>=2 && chosen[0]->power<2*(e/chosen[0]->power))examine(e);
        I remain=B/e;
        int start=lower_bound(factors.begin()+pos,factors.end(),remain,
                [](const Factor& f,I bound){return f.power>bound;})-factors.begin();
        for(int i=start;i<(int)factors.size();i++)if(e%factors[i].p){
            chosen.push_back(&factors[i]);self(self,i+1,e*factors[i].power);chosen.pop_back();
        }
    };
    pick(pick,0,1);
    cerr<<"centers "<<centers<<" pairs "<<trials<<" passes "<<passes<<endl;
}
