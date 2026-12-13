// Projection sieve for four coprime opposite pairs. C++20, signed 128 bit integers.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <set>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Assertions must be enabled
#endif
using namespace std;
using W = __int128_t;
using I = int64_t;
using L = array<int,4>;
using Map = array<L,2>;
using Pair = array<int,2>;
constexpr int WIDTH = 4096;
constexpr int MAXN = 255;
constexpr int MAXP = 64;
const vector<int> first = {223,367,199,463,751,599,631,743,719,607,359,727,191,439,263,487,271,479,383,239};
using Sig = array<int,6>;

int inner(const L &v,const L &w) {
    return inner_product(v.begin(),v.end(),w.begin(),0);
}
Map transform(Map m,int k) {
    for(auto &v:m) {
        if(k&1) { swap(v[0],v[1]); v[3]=-v[3]; }
        if(k&2) { v[1]=-v[1]; swap(v[2],v[3]); }
        if(k&4) for(int &x:v) x=-x;
    }
    return m;
}
vector<Map> maps(int triple) {
    // Include every signed ordered projection. For triples the shared term
    // has the same sign in both forms. Quotient by square symmetries.
    set<Map> S;
    L v={0,1,2,3};
    do {
        for(int i:{1,-1}) for(int j:{1,-1}) for(int k:{1,-1}) {
            if(triple && k<0) continue;
            Map m{};
            m[0][v[0]]=1; m[0][v[1]]=i;
            m[1][v[triple?0:2]]=k; m[1][v[triple?2:3]]=j;
            Map best=m;
            for(int b=1;b<8;b++) best=min(best,transform(m,b));
            S.insert(best);
        }
    } while(next_permutation(v.begin(),v.end()));
    assert(S.size()<=32);
    return {S.begin(),S.end()};
}

bool prime(int p) {
    for(int i=2;i*i<=p;i++) if(p%i==0) return false;
    return p>1;
}
int mod(int x,int p) { x%=p; return x<0?x+p:x; }
struct Circle {
    int p,n;
    vector<int> inv,logdir;
    vector<L> points;
    Circle(int prime_) : p(prime_), n((p+1)/4), inv(p), logdir(p+1) {
        assert(prime(p) && p%4==3 && n<=MAXN);
        inv[1]=1;
        for(int j=2;j<p;j++) inv[j]=p-p/j*inv[p%j]%p;
        // Coordinates of Phi(1+ia), including the direction at infinity.
        auto phase=[&](int a){
            if(a==p)return Pair{1,0};
            int d=inv[(1+a*a)%p];
            int x=mod((1-a*a)%p*d,p), y=(2*a*d)%p;
            return Pair{mod(x*x-y*y,p),2*x*y%p};
        };
        vector<Pair> values;
        vector<int> log(p*p,-1);
        for(int a=1;a<p;a++) {
            Pair w=phase(a);
            int x=1,y=0;
            values.clear();
            do {
                values.push_back({x,y});
                int u=mod(x*w[0]-y*w[1],p);
                y=(x*w[1]+y*w[0])%p; x=u;
            } while(x!=1 || y!=0);
            if(int(values.size())==2*n)break;
        }
        assert(int(values.size())==2*n);
        vector<vector<int>> sin(p);
        for(int i=0;i<2*n;i++) {
            auto [x,y]=values[i];
            log[x*p+y]=i; sin[y].push_back(i);
        }
        for(int a=0;a<=p;a++) {
            auto [x,y]=phase(a);
            logdir[a]=log[x*p+y];
            assert(logdir[a]>=0);
        }
        for(int a=0;a<2*n;a++) for(int b=a%2;b<2*n;b+=2) {
            int x=values[a][1], y=values[b][1];
            for(int c:sin[(x+y)%p]) if(c%2==a%2)
                for(int d:sin[mod(x-y,p)]) if(d%2==a%2)
                    points.push_back({a,b,c,d});
        }
    }
    int exponent(int a,int b) const {
        assert(a%p || b%p);
        return logdir[a%p ? b%p*inv[a%p]%p : p]%n;
    }
};

struct Test {
    int n,offset;
    vector<uint32_t> masks;
    array<unsigned char,12*MAXN+1> rem;
    Test(const Circle &C,const vector<Map>&M) : n(C.n),offset(6*n*(1+WIDTH)),masks(n*n) {
        for(int i=0;i<=12*n;i++) rem[i]=i%n;
        for(auto v:C.points) for(size_t j=0;j<M.size();j++) {
            int x=inner(v,M[j][0]), y=inner(v,M[j][1]);
            assert(x%2==0 && y%2==0);
            masks[mod(x/2,n)*n+mod(y/2,n)] |= uint32_t(1)<<j;
        }
    }
    inline uint32_t get(int v) const {
        int z=offset+v;
        return masks[rem[z%WIDTH]*n+rem[z/WIDTH]];
    }
};

const Pair axes[4]={{1,0},{0,1},{1,1},{1,-1}};
struct Template {
    Sig c;
};
vector<Template> templates(int k, int triple) {
    // Canonical signed tuples modulo global negation, and either the six
    // permutations of a triple or the signed permutations of two axes.
    int types=triple?3:4;
    vector<Template> out;
    array<int,4> taken{};
    array<Pair,6> A{};
    auto dfs=[&](auto&& self,int j)->void{
        if(j<k) {
            for(int i=0;i<types;i++){
                if(taken[i]==(triple || i<2?2:1))continue;
                taken[i]++;
                for(int sign:{1,-1}) {
                    A[j]={sign*axes[i][0],sign*axes[i][1]};
                    self(self,j+1);
                }
                taken[i]--;
            }
            return;
        }
        if(count(taken.begin(),taken.end(),0)>2) return;
        for(int b=0;b<(triple?12:8);b++){
            array<Pair,6> T{};
            for(int a=0;a<k;a++) {
                auto [x,y]=A[a];
                if(triple) {
                    int sign=(b&1)?-1:1;
                    int c=(b/2)%3;
                    int z[3]={0,-x,-y};
                    int q=(b<6?1:2);
                    T[a]={sign*(z[c]-z[(c+q)%3]), sign*(z[c]-z[(c+3-q)%3])};
                } else {
                    if(b&1)swap(x,y);
                    T[a]={b&2?-x:x,b&4?-y:y};
                }
            }
            if(T<A)return;
        }
        Template t{};
        for(int a=0;a<k;a++) t.c[a]=A[a][0]+WIDTH*A[a][1];
        out.push_back(t);
    };
    dfs(dfs,0);
    return out;
}

struct Atom {
    int a,b,n;
    array<unsigned char,MAXP> q;
};
using Indices = array<const Atom*,6>;
struct Sieve {
    vector<Circle> data;
    array<vector<Test>,2> tables;
    array<array<vector<Template>,7>,2> sets;
    Sieve(int count) {
        vector<int> ps=first;
        for(int p=1019;p>=3;p-=4) if(prime(p) && find(ps.begin(),ps.end(),p)==ps.end())ps.push_back(p);
        assert(count>0 && count<=MAXP && count<=(int)ps.size());
        for(int i=0;i<count;i++)data.emplace_back(ps[i]);
        for(int d:{0,1}) {
            auto M=maps(d);
            cerr<<(d?"triple":"pairs")<<" maps "<<M.size()<<", templates";
            for(int k=2;k<=6;k++){
                sets[d][k]=templates(k,d);
                cerr<<" "<<sets[d][k].size();
            }
            cerr<<"\n";
            for(auto &C:data)tables[d].emplace_back(C,M);
        }
    }
    template<int K>
    static inline int dot(const Indices& A, const Sig& c, int j) {
        int z=0;
        for(int i=0;i<K;i++)z+=A[i]->q[j]*c[i];
        return z;
    }
    template<int K>
    I run(const Indices &A, I& hits) const {
        I tests=0;
        for(int d=0;d<2;d++){
            const Test* M=tables[d].data();
            tests+=sets[d][K].size();
            for(const auto &t:sets[d][K]){
                uint32_t mask=M[0].get(dot<K>(A,t.c,0));
                if(!mask)continue;
                for(int j=1;mask && j<(int)data.size();j++) mask&=M[j].get(dot<K>(A,t.c,j));
                if(mask) {
                    ++hits;
                    #pragma omp critical
                    {
                        cout<<"hit "<<d<<" "<<K<<" "<<mask;
                        for(int i=0;i<K;i++)cout<<" "<<A[i]->a<<" "<<A[i]->b<<" "<<t.c[i];
                        cout<<'\n';
                    }
                }
            }
        }
        return tests;
    }
    I check(int k,const Indices &A,I& hits) const {
        switch(k){
            case 2:return run<2>(A,hits);
            case 3:return run<3>(A,hits);
            case 4:return run<4>(A,hits);
            case 5:return run<5>(A,hits);
            case 6:return run<6>(A,hits);
        }
        abort();
    }
};

bool exclude(int p) {
    // A full prime has a nonzero t with t,1+t,1-t all fourth powers
    // for 1 mod 8, all squares for 5 mod 8.
    vector<bool> ok(p);
    for(int a=1;a<p;a++) {
        int b=a*a%p;
        if(p%8==1) b=b*b%p;
        ok[b]=true;
    }
    for(int t=2;t<p-1;t++)if(ok[t] && ok[t+1] && ok[p+1-t])return false;
    return true;
}

int main(int argc,char**argv) {
    int exponent=argc>1?atoi(argv[1]):14;
    assert(2<=exponent && exponent<=22);
    W B=1;
    for(int i=0;i<exponent;i++)B*=10;
    int top=1;
    while(W(top+1)*(top+1)*(top+1)*29<=B)++top;
    // For k>=2 known directions, their largest norm times the product
    // of the two omitted norms is at least its cube.
    Sieve s(argc>2?atoi(argv[2]):36);
    vector<int> forbidden;
    for(int p=5;p<=2000;p+=4) if(prime(p) && exclude(p))forbidden.push_back(p);
    assert(!forbidden.empty() && forbidden[0]==5 && forbidden[1]==13 && forbidden[2]==17);
    vector<Atom> atoms;
    for(int a=1;a*a<=top;a+=2)for(int b=2;a*a+b*b<=top;b+=2) {
        int n=a*a+b*b;
        if(gcd(a,b)!=1)continue;
        if(any_of(forbidden.begin(),forbidden.end(),[&](int p){return n%p==0;}))continue;
        Atom t{a,b,n,{}};
        for(int j=0;j<(int)s.data.size();j++) t.q[j]=s.data[j].exponent(a,b);
        atoms.push_back(t);
    }
    sort(atoms.begin(),atoms.end(),[](const Atom& a,const Atom& b){return a.n<b.n;});
    cerr<<"max norm "<<top<<", atoms "<<atoms.size()<<", forbidden";
    for(int p:forbidden)cerr<<" "<<p;
    cerr<<'\n';
    I total[7]={}, cases[7]={},hits=0;
    // Scheduling by the first two indices keeps the largest jobs separate.
    // Limit the inner sum to the initial pair satisfying the product test.
    vector<pair<int,int>> blocks;
    for(int i=0;i<(int)atoms.size();i++){
        W cap=B/atoms[i].n;
        for(int j=i+1;j<(int)atoms.size();j+=(j<300?1:64)){
            I n=atoms[j].n;
            if(W(n)*n*n>cap)break;
            blocks.emplace_back(i,j);
        }
    }
    cerr<<"work blocks "<<blocks.size()<<'\n';
    int shards=argc>3?atoi(argv[3]):1, shard=argc>4?atoi(argv[4]):0;
    assert(0<=shard && shard<shards && shards<=4096);
    cerr<<"shard "<<shard<<" / "<<shards<<"\n";
    #pragma omp parallel for schedule(dynamic,1) reduction(+:total[:7],cases[:7],hits)
    for(I task=shard;task<(I)blocks.size();task+=shards){
        auto [i,first]=blocks[task];
        Indices A{&atoms[i]};
        auto dfs=[&](auto&& self,int k,int j,I prod)->void{
            W maxcub=B/prod;
            for(int m=j;m<(int)atoms.size() && (k!=1 || m<first+(first<300?1:64));m++){
                I n=atoms[m].n;
                if(W(n)*n*n>maxcub)return;
                if(gcd(n,prod)!=1)continue;
                A[k]=&atoms[m];
                ++cases[k+1];
                total[k+1]+=s.check(k+1,A,hits);
                if(k+1<6){
                    assert(W(prod)*n<(W(1)<<63));
                    self(self,k+1,m+1,prod*n);
                }
            }
        };
        dfs(dfs,1,first,atoms[i].n);
    }
    for(int k=2;k<=6;k++)cout<<k<<" "<<cases[k]<<" "<<total[k]<<'\n';
    cout<<"survivors "<<hits<<endl;
    return 0;
}
