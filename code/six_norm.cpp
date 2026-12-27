// Six-prime norm sieve. Only the all-plus unit projection is used.
// Generate all triples of disjoint oriented pairs up to permutation and conjugation.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
#include <array>
using namespace std;
using U=uint64_t;
struct G{int x,y;};
bool prime(int p){
    for(int t=2;t*t<=p;t++)if(p%t==0)return false;
    return p>1;
}
int power(int a,int n,int p){
    int s=1;
    for(;n;n/=2,a=int((int64_t)a*a%p))if(n%2)s=int((int64_t)s*a%p);
    return s;
}
G represent(int p){
    for(int a=1;a*a<p;a+=2)for(int b=2;a*a+b*b<=p;b+=2)
        if(a*a+b*b==p)return {a,b};
    abort();
}
struct Field{
    int q,m;
    vector<int> logTable;
    vector<unsigned char> accept;
    G mul(G a,G b)const{
        return {(a.x*b.x-a.y*b.y+q*q)%q,(a.x*b.y+a.y*b.x)%q};
    }
    G phase(G g)const{
        g.x%=q;g.y%=q;
        int inv=power((g.x*g.x+g.y*g.y)%q,q-2,q);
        assert(inv);
        G z=mul(mul(g,g),{inv,0});
        z=mul(z,z);return mul(z,z);
    }
    int index(G z)const{return z.x*q+z.y;}
    int exponent(G g)const{int i=logTable[index(phase(g))];assert(i>=0);return i;}
    explicit Field(int p):q(p),m((p+1)/4),logTable(p*p,-1),accept(m*m){
        vector<G> group;
        for(int y=1;y<p;y++){
            G g=phase({1,y}),z{1,0};
            group.clear();
            do{group.push_back(z); z=mul(z,g);}while(z.x!=1||z.y!=0);
            if(int(group.size())==m)break;
        }
        assert(int(group.size())==m);
        vector<int> sq(p);
        for(int i=0;i<p;i++)sq[i*i%p]=1;
        for(int a=0;a<m;a++){
            logTable[index(group[a])]=a;
            for(int b=0;b<m;b++){
                int x=1+group[a].x+group[b].x,y=group[a].y+group[b].y;
                accept[a*m+b]=sq[(x*x+y*y)%p];
            }
        }
    }
};
struct Pair{int a,b;};
struct Batch{
    U disjoint=0,left=0;
    string output;
};
constexpr int FAST=12;
Batch search(const vector<Field>& fs,const vector<int>& P,const vector<G>& Gs,
             int lo,int hi,int numerator,int denominator){
    Batch out;
    int low=1;
    while(P[low]*numerator<P[lo]*denominator)++low;
    vector<Pair> v;
    vector<int> start(hi+1);
    for(int a=low;a<hi;++a){
        start[a]=int(v.size());
        for(int b=low;b<a;++b)for(int sa:{1,-1})for(int sb:{1,-1})
            v.push_back({a*sa,b*sb});
    }
    start[hi]=int(v.size());
    int n=int(v.size()),words=(n+63)/64;
    if(n<60)return out;
    vector<vector<unsigned char>> logs(fs.size(),vector<unsigned char>(n));
    array<vector<U>,FAST> masks;
    for(size_t f=0;f<fs.size();++f){
        const auto& F=fs[f];
        int m=F.m;
        vector<int> value(hi);
        for(int i=low;i<hi;++i)value[i]=F.exponent(Gs[i]);
        for(int j=0;j<n;j++){
            auto [a,b]=v[j];
            logs[f][j]=((a<0?-1:1)*value[abs(a)]+(b<0?-1:1)*value[abs(b)]+2*m)%m;
        }
        if(f>=FAST)continue;
        vector<U> bits(m*words);
        for(int j=0;j<n;j++)bits[logs[f][j]*words+j/64]|=U(1)<<(j%64);
        masks[f].assign(m*m*words,0);
        for(int x=0;x<m;x++)for(int y=0;y<m;y++)for(int z=0;z<m;z++)
            if(F.accept[((y-x+m)%m)*m+(z-x+m)%m]){
                auto ptr=&masks[f][(x*m+y)*words];
                for(int w=0;w<words;w++)ptr[w]|=bits[z*words+w];
            }
    }
    for(int a=lo;a<hi;++a){
        int lower=low;
        while(P[lower]*numerator<P[a]*denominator)++lower;
        if(a-lower<5)continue;
        for(int i=start[a];i<start[a+1];i++){
            auto [u,b]=v[i];
            if(u<0||abs(b)<lower)continue;
            array<const U*,FAST> base;
            for(int f=0;f<FAST;f++)base[f]=&masks[f][int(logs[f][i])*fs[f].m*words];
            for(int j=start[lower];j<start[a];j++){
                auto [c,d]=v[j];
                if(abs(d)<lower||abs(c)==abs(b)||abs(d)==abs(b))continue;
                int first=start[lower],end=start[abs(c)];
                if(end<=first)continue;
                array<const U*,FAST> ptr;
                for(int f=0;f<FAST;f++)ptr[f]=base[f]+logs[f][j]*words;
                for(int w=first/64;w<=(end-1)/64;++w){
                    U mask=ptr[0][w];
                    for(int f=1;f<FAST;f++)mask&=ptr[f][w];
                    while(mask){
                        int k=w*64+__builtin_ctzll(mask);
                        mask&=mask-1;
                        if(k<first||k>=end)continue;
                        auto [r,s]=v[k];
                        if(abs(s)<lower||abs(r)==abs(b)||abs(s)==abs(b)||
                           abs(r)==abs(d)||abs(s)==abs(d))continue;
                        ++out.disjoint;
                        bool ok=true;
                        for(size_t f=FAST;f<fs.size();++f){
                            int m=fs[f].m,x=logs[f][i];
                            if(!fs[f].accept[((logs[f][j]-x+m)%m)*m+(logs[f][k]-x+m)%m]){
                                ok=false;break;
                            }
                        }
                        if(ok){
                            ++out.left;
                            for(int t:{u,b,c,d,r,s})out.output+=to_string(t<0?-P[-t]:P[t])+" ";
                            out.output+="\n";
                        }
                    }
                }
            }
        }
    }
    return out;
}
int main(int argc,char**argv){
    if(argc!=5){cerr<<"usage: six_norm X modulus ratio_numerator ratio_denominator\n";return 1;}
    int X=stoi(argv[1]),step=stoi(argv[2]),A=stoi(argv[3]),B=stoi(argv[4]);
    assert(X>=17 && X<=150000 && (step==8||step==16) && 0<B && B<A && A<=10000);
    vector<Field> fields;
    for(int q=11;q<600;q+=4)if(prime(q))fields.emplace_back(q);
    rotate(fields.begin(),fields.begin()+6,fields.begin()+18);
    vector<int> P(1);
    vector<G> Gs(1);
    for(int p=1+step;p<=X;p+=step)if(prime(p)&&power(2,(p-1)/4,p)==1){
        P.push_back(p);Gs.push_back(represent(p));
    }
    int n=int(P.size())-1;
    U count=0;
    for(int i=1;i<=n;i++){
        int t=1;
        while(P[t]*A<P[i]*B)++t;
        U k=i-t;
        if(k>=5)count+=k*(k-1)*(k-2)*(k-3)*(k-4)*4;
    }
    constexpr int batch=8;
    vector<Batch> res((n+batch-1)/batch);
    #pragma omp parallel for schedule(dynamic)
    for(int l=int(res.size())-1;l>=0;--l)
        res[l]=search(fields,P,Gs,1+l*batch,min(1+(l+1)*batch,n+1),A,B);
    Batch all;
    for(auto &r:res){
        all.disjoint+=r.disjoint;all.left+=r.left;
        cout<<r.output;
    }
    cerr<<X<<" 1 mod "<<step<<" ratio "<<A<<"/"<<B<<" primes "<<n
        <<" tests "<<count<<" after "<<FAST<<" fields "<<all.disjoint
        <<" after "<<fields.size()<<" fields "<<all.left<<"\n";
}
