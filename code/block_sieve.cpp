// Search for a necessary three-slot condition, including one free block.
// C++17, signed 64-bit residues with signed 128-bit multiplication.
#include <algorithm>
#include <cassert>
#include <numeric>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <unordered_map>
#include <string>
using namespace std;
using L=long long;
using U=unsigned long long;
L mul(L a,L b,L m){return (__int128)a*b%m;}
L pw(L a,L k,L m){
    L v=1;
    for(;k;k>>=1,a=mul(a,a,m))if(k&1)v=mul(a,v,m);
    return v;
}
bool prime(int p){
    for(int k=2;k*k<=p;k++)if(p%k==0)return false;
    return p>=2;
}
bool admissible(int p){
    vector<bool> v(p);
    for(int i=1;i<p;i++) v[pw(i,4,p)]=true;
    for(int i=2;i<p-1;i++)if(v[i] && v[i+1] && v[p+1-i])return true;
    return false;
}
struct P{int p,x,y;};
P represent(int p){
    for(int x=1;x*x<p;x+=2)
        for(int y=2;x*x+y*y<=p;y+=2)
            if(x*x+y*y==p)return {p,x,y};
    abort();
}
struct Pair{L r; int a,b,sign;};
struct Record {U trials=0, hits=0, distinct=0; int p=0,size=0; string log;};
Record search(int p,const vector<P>& pool, int lower,int upper,L root=0,int a=0,int b=0){
    L M=(L)p*p*p*p, tot=M-M/p;
    L I=1;
    if(root){
        tot=M-M/a;
        if(b!=a)tot-=tot/b;
        I=root;
        // Two Newton steps lift a square root of -1 from p to p^4.
        for(int j=0;j<2;j++)
            I=(I+M-mul(mul(I,I,M)+1,pw(2*I,tot-1,M),M))%M;
    }else{
        while((I*I+1)%p)I++;
        I=pw(I,(L)p*p*p,M);
    }
    assert(mul(I,I,M)==M-1);
    vector<pair<int,L>> factors;
    for(auto q:pool)if(lower<=q.p && q.p<=upper && gcd(q.p,p)==1){
        L t=mul(q.y,I,M), u=(q.x+t)%M, v=(q.x+M-t)%M;
        assert(mul(u,v,M)==q.p%M);
        L w=pw(mul(u,pw(v,tot-1,M),M),4,M);
        factors.push_back({q.p,w});
        factors.push_back({-q.p,pw(w,tot-1,M)});
    }
    vector<Pair> list;
    for(auto [a,x]:factors)for(auto [b,y]:factors)if(abs(a)<abs(b)){
        L v=mul(x,y,M);
        assert(v);
        list.push_back({min(v,M-v),a,b,v<=M/2?1:-1});
    }
    sort(list.begin(),list.end(),[](auto a,auto b){return a.r<b.r;});
    constexpr U BITS=1<<21;
    vector<U> filter(BITS/64);
    unordered_multimap<L,int> index;
    int n=(int)list.size();
    for(int i=0;i<n;i++){
        L z=list[i].r;
        filter[(z&(BITS-1))>>6]|=1ULL<<(z&63);
        index.emplace(z,i);
    }
    Record out;
    out.p=p;out.size=n;
    auto check=[&](int i,int j,L c,int sign){
        auto [start,end]=index.equal_range(c);
        for(;start!=end;++start){
            int k=start->second;
            if(k<j)continue;
            out.hits++;
            auto x=list[i],y=list[j],z=list[k];
            int t[]={abs(x.a),abs(x.b),abs(y.a),abs(y.b),abs(z.a),abs(z.b)};
            sort(t,t+6);
            if(adjacent_find(t,t+6)!=t+6)continue;
            ++out.distinct;
            for(int b:{p,x.a,x.b,x.sign,y.a,y.b,y.sign,z.a,z.b,sign*z.sign})
                out.log+=to_string(b)+" ";
            out.log+='\n';
        }
    };
    vector<L> residues;
    for(auto t:list)residues.push_back(t.r);
    for(int i=0;i<n;i++){
        L x=residues[i];
        if(3*x>M)break;
        auto first=residues.begin()+i;
        int mid=upper_bound(first,residues.end(),M/2-x)-residues.begin();
        int last=upper_bound(first,residues.end(),(M-x)/2)-residues.begin();
        out.trials+=last-i;
        for(int j=i;j<mid;j++){
            L c=x+residues[j];
            if((filter[(c&(BITS-1))>>6]>>(c&63))&1)check(i,j,c,-1);
        }
        for(int j=mid;j<last;j++){
            L c=M-x-residues[j];
            if((filter[(c&(BITS-1))>>6]>>(c&63))&1)check(i,j,c,1);
        }
    }
    return out;
}
int main(int argc,char **argv){
    if(argc!=4 && argc!=5){cerr<<"usage: block_sieve bound free|largest|twice|tight threads [composite]\n";return 1;}
    int X=atoi(argv[1]),workers=atoi(argv[3]);
    string mode=argv[2];
    if(X<17||X>40000||workers<1||workers>16||
       (mode!="free"&& mode!="largest"&& mode!="twice"&&mode!="tight"))return 1;
    vector<P> pool;
    for(int p=17;p<=X;p+=16)if(prime(p)&&admissible(p))pool.push_back(represent(p));
    bool composite=argc==5;
    if(composite && (string(argv[4])!="composite" || mode=="free"))return 1;
    struct Task{int p,lower,upper; L root; int a,b;};
    vector<Task> jobs;
    if(!composite){
        for(auto z:pool){
            int p=z.p;
            int lower=mode=="twice"?(p+1)/2:mode=="tight"?(4*p+4)/5:1;
            jobs.push_back({p,lower,mode=="free"?X:p,0,0,0});
        }
    }else{
        assert(!pool.empty() && pool.front().p==113);
        for(auto x:pool)for(auto y:pool)if(x.p<=y.p && x.p*y.p<=X){
            int p=x.p*y.p;
            int lower=mode=="twice"?(p+1)/2:mode=="tight"?(4*p+4)/5:1;
            int upper=mode=="twice"?min(X,2*p):mode=="tight"?min(X,5*p/4):X;
            // This mode needs every other block in the window to be prime.
            for(auto r:pool)for(auto t:pool)
                if(lower<=r.p*t.p && r.p*t.p<=upper && gcd(p,r.p*t.p)==1){
                    cerr<<"two compatible composite blocks\n";
                    return 2;
                }
            int roots=0;
            for(L i=1;i<=p/2;i++)if((i*i+1)%p==0){
                jobs.push_back({p,lower,upper,i,x.p,y.p});
                ++roots;
            }
            assert(roots==(x.p==y.p?1:2));
        }
    }
    int n=jobs.size();
    vector<Record> result(n);
    #pragma omp parallel for schedule(dynamic,1) num_threads(workers)
    for(int i=n-1;i>=0;i--){
        auto t=jobs[i];
        result[i]=search(t.p,pool,t.lower,t.upper,t.root,t.a,t.b);
    }
    U trials=0,hits=0,distinct=0;
    for(auto& r:result){
        cout<<r.log;
        trials+=r.trials;hits+=r.hits;distinct+=r.distinct;
    }
    cerr<<X<<" "<<mode<<(composite?" composite roots ":" primes ")<<n<<" probes "<<trials<<" matches "<<hits
        <<" disjoint "<<distinct<<"\n";
}
