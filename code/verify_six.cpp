// Independent verifier for six_norm through 100000, p = 1 mod 16, ratio <= 5/4.
// g++ -O3 -march=native -std=c++17 -fopenmp code/verify_six.cpp -o /tmp/recheck
// OMP_NUM_THREADS=6 /tmp/recheck [100000]
// Minimum-prime-first recursion. No cyclic exponents. Reconstruct phases
// directly and test lengths using their three pairwise scalar products.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
using Count=uint64_t;
struct Prime{int p,x,y;};
struct Pair{int i,j;};
using Mask=uint64_t;
struct Z{int a,b;};
struct Mod{
    int p,m;
    vector<unsigned char> ok,mul_table,prime_codes;
    Mod(int p_,const vector<Prime>& primes):p(p_){
        vector<int> sq(p),id(p*p,-1);
        vector<Z> group;
        auto prod=[&](Z z,Z w){return Z{(z.a*w.a+p*p-z.b*w.b)%p,(z.a*w.b+z.b*w.a)%p};};
        auto code=[&](Z x){return id[x.a*p+x.b];};
        for(int a=0;a<p;a++)sq[a*a%p]=1;
        // Fourth powers on the unit circle are exactly the roots of z^((p+1)/4)=1.
        for(int a=0;a<p;a++)for(int b=0;b<p;b++)if((a*a+b*b)%p==1){
            Z z{1,0};
            for(int i=0;i<(p+1)/4;i++)z=prod(z,{a,b});
            if(z.a==1&&z.b==0){
                id[a*p+b]=int(group.size());
                group.push_back({a,b});
            }
        }
        m=int(group.size());assert(m==(p+1)/4 && m<256);
        for(auto z:group)for(auto w:group){
            int k=code(prod(z,w));assert(k>=0);
            mul_table.push_back(k);
            auto dot=[](Z s,Z t){return s.a*t.a+s.b*t.b;};
            for(auto t:group)
                ok.push_back(sq[(3+2*(dot(z,w)+dot(z,t)+dot(w,t)))%p]);
        }
        for(auto g:primes){
            int inv=1;
            while((int64_t(g.p)*inv)%p!=1)inv++;
            Z z{g.x%p,g.y%p};
            Z f=prod(prod(z,z),{inv,0});
            f=prod(f,f);f=prod(f,f);
            int a=code(f),b=code({f.a,(p-f.b)%p});
            assert(a>=0&&b>=0);
            prime_codes.push_back(a);
            prime_codes.push_back(b);
        }
    }
    int pair_id(Pair x)const{return mul_table[prime_codes[x.i]*m+prime_codes[x.j]];}
    bool accept(int i,int j,int k)const{return ok[(i*m+j)*m+k];}
};
struct Result{Count total=0,first=0,last=0;};
#ifdef OLD_FIELDS
constexpr int initial=9;
#else
constexpr int initial=12;
#endif
Result verify(int base,const vector<Prime>&primes,const vector<Mod>&mods){
    Result r;
    int end=base+1;
    while(end<int(primes.size())&&primes[end].p*4<=primes[base].p*5)end++;
    if(end<base+6)return r;
    vector<Pair> lead,rest;
    for(int i=2*base+2;i<2*end;i++){
        lead.push_back({2*base,i});
        for(int j=2*(i/2+1);j<2*end;j++)rest.push_back({i,j});
    }
    int n=int(rest.size()),words=(n+63)/64;
    vector<vector<Mask>> allowed(end,vector<Mask>(words));
    for(int t=base+1;t<end;t++)for(int k=0;k<n;k++)
        if(rest[k].i/2!=t && rest[k].j/2!=t)allowed[t][k/64]|=Mask(1)<<(k%64);
    vector<vector<unsigned char>> L(mods.size()),R(mods.size());
    array<vector<Mask>,initial> ok;
    for(int h=0;h<int(mods.size());h++){
        auto& q=mods[h];
        for(auto s:lead)L[h].push_back(q.pair_id(s));
        for(auto s:rest)R[h].push_back(q.pair_id(s));
        if(h>=initial)continue;
        vector<Mask> ids(q.m*words);
        for(int k=0;k<n;k++)ids[R[h][k]*words+k/64]|=Mask(1)<<(k%64);
        ok[h].resize(q.m*q.m*words);
        for(int i=0;i<q.m*q.m;i++)for(int k=0;k<q.m;k++)if(q.ok[i*q.m+k])
            for(int w=0;w<words;w++)ok[h][i*words+w]|=ids[k*words+w];
    }
    for(int i=0;i<int(lead.size());i++){
        int mate=lead[i].j/2;
        for(int j=0;j<n;j++){
            int a=rest[j].i/2,b=rest[j].j/2;
            if(a==mate||b==mate)continue;
            array<const Mask*,initial> pass;
            for(int h=0;h<initial;h++)pass[h]=&ok[h][(L[h][i]*mods[h].m+R[h][j])*words];
            for(int w=(j+1)/64;w<words;w++){
                Mask bits=allowed[mate][w]&allowed[a][w]&allowed[b][w];
                if(w==(j+1)/64)bits&=~Mask(0)<<((j+1)%64);
                r.total+=__builtin_popcountll(bits);
                for(int h=0;h<initial;h++)bits&=pass[h][w];
                while(bits){
                    int k=64*w+__builtin_ctzll(bits);bits&=bits-1;
                    ++r.first;
                    int h=initial;
                    while(h<int(mods.size())&&mods[h].accept(L[h][i],R[h][j],R[h][k]))h++;
                    if(h==int(mods.size()))++r.last;
                }
            }
        }
    }
    return r;
}
int main(int argc,char** argv){
    int maxp=argc==2?atoi(argv[1]):40000;
    assert(maxp>=40000 && maxp<=100000);
    vector<bool> composite(maxp+1);
    vector<Prime> primes;
    vector<int> fields;
    for(int p=2;p<=maxp;p++)if(!composite[p]){
        for(int i=2*p;i<=maxp;i+=p)composite[i]=true;
        if(p>=11&&p<600&&p%4==3)fields.push_back(p);
        if(p%16!=1)continue;
        // Gauss criterion for 2 a fourth power, checked separately by brute force.
        bool fourth=false;
        for(int i=1;i<p;++i){int y=int64_t(i)*i%p;if(int64_t(y)*y%p==2){fourth=true;break;}}
        bool found=false;
        for(int y=8;y*y<p;y+=8)for(int x=1;x*x<p;x+=2)if(x*x+y*y==p){
            primes.push_back({p,x,y});
            found=true;
        }
        assert(fourth==found);
    }
#ifndef OLD_FIELDS
    rotate(fields.begin(),fields.begin()+6,fields.begin()+18);
#endif
    vector<Mod> mods;
    for(int q:fields)mods.emplace_back(q,primes);
    vector<int> limits={10000,25000,40000};
    if(maxp>40000)limits.push_back(maxp);
    for(int limit:limits){
        vector<Prime> p;
        for(auto s:primes)if(s.p<=limit)p.push_back(s);
        Count total=0,first=0,last=0;
        #pragma omp parallel for reduction(+:total,first,last) schedule(dynamic)
        for(int i=int(p.size())-1;i>=0;i--){
            auto r=verify(i,p,mods);
            total+=r.total;first+=r.first;last+=r.last;
        }
        cout<<limit<<" primes "<<p.size()<<" disjoint "<<total<<" after "<<initial<<" primes "<<first<<" after "<<fields.size()<<" primes "<<last<<endl;
        if(last)return 1;
    }
}
