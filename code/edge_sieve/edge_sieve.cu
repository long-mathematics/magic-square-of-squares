// Exhaustive edge-pair sieve for the 3 x 3 square of distinct squares.
// Compile with nvcc -O3 -std=c++20 -arch=sm_86 edge_sieve.cu -o edge_sieve
#include <cuda_runtime.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <set>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Do not disable assertions
#endif
using namespace std;
using I = long long;
using Wide = __int128_t;
using U = unsigned;
using Byte = unsigned char;
using Point = array<int,2>;
static void check(cudaError_t e, int line) {
    if(e!=cudaSuccess) {
        fprintf(stderr,"CUDA error line %d: %s\n",line,cudaGetErrorString(e));
        exit(2);
    }
}
#define CUDA(x) check((x),__LINE__)
template<typename T> T* device(size_t n) {
    T* p;
    CUDA(cudaMalloc((void**)&p,n*sizeof(T)));
    return p;
}
template<typename T> T* upload(const vector<T>& a) {
    auto p=device<T>(a.size());
    CUDA(cudaMemcpy(p,a.data(),a.size()*sizeof(T),cudaMemcpyHostToDevice));
    return p;
}
constexpr int G=10;         // maximum number of prefix factors
constexpr int FAST=6, AUX=32;
constexpr int THREADS=128, STEPS=512;
constexpr int MAXJ=1<<18, MAXH=1<<25, MAXS=1<<20;
constexpr int MAXK=12;     // 5^12 > sqrt(2*10^16)
constexpr I BATCH=I(1)<<36;
constexpr int primes[AUX]={127,107,103,67,79,83,991,919,823,607,
    907,839,883,463,439,967,571,947,719,727,367,223,487,599,251,211,199,479,751,631,743,271};
constexpr int orders[FAST]={32,27,26,17,20,21};
bool prime(int p) {
    for(int t=2;t*t<=p;t++)if(p%t==0)return false;
    return p>=2;
}
int mod(int x,int n) {x%=n;return x<0?x+n:x;}

// At an inert auxiliary prime r, log Phi(x+iy) is needed only modulo (r+1)/4.
// Translating one log by (r+1)/4 negates that sine and permutes corner tests.
struct Circle {
    int r,n;
    vector<int> inv,slope;
    vector<Byte> allowed;
    Circle(int p) : r(p), n((p+1)/4), inv(p), slope(p+1), allowed(n*n) {
        assert(prime(r)&&r%4==3&&n<=255);
        inv[1]=1;
        for(int j=2;j<p;j++)inv[j]=r-r/j*inv[r%j]%r;
        auto phase=[&](int t) {
            if(t==p)return Point{1,0};
            int f=inv[(1+t*t)%p];
            int x=mod((1-t*t)%p*f,p),y=2*t*f%p;
            return Point{mod(x*x-y*y,p),2*x*y%p};
        };
        vector<int> logs(p*p,-1);
        vector<Point> values;
        for(int a=1;a<p;a++) {
            auto [u,v]=phase(a); int x=1,y=0;
            values.clear();
            do {
                values.push_back({x,y});
                int w=mod(x*u-y*v,p);
                y=(x*v+y*u)%p;x=w;
            } while(x!=1 || y!=0);
            if(int(values.size())==2*n)break;
        }
        assert(int(values.size())==2*n);
        for(int i=0;i<2*n;i++)logs[values[i][0]*p+values[i][1]]=i;
        for(int t=0;t<=p;t++){
            auto [x,y]=phase(t);
            assert(logs[x*p+y]>=0);
            slope[t]=logs[x*p+y]%n;
        }
        vector<bool> twice(p);
        for(int x=0;x<p;x++)twice[2*x*x%p]=true;
        for(int c=0;c<n;c++)for(int d=0;d<n;d++){
            bool ok=true;
            for(int a:{-1,1})for(int b:{-1,1})
                if(!twice[mod(2+a*values[c][1]+b*values[d][1],p)])ok=false;
            allowed[c*n+d]=ok;
        }
    }
    int exponent(int x,int y) const {
        assert(x%r || y%r);
        return slope[x%r?(y%r)*inv[x%r]%r:r];
    }
};

struct Power {int value,p,k,flex,x,y;};
struct Tail {int pos,c,d;};
struct Small {U log,kind;int prime;};
struct All {Byte log[AUX];};
struct Job {
    int ids[G];
    int size,mode,skip,count,begin,end;
    int width,blocksA,block0;
};
struct Hit {int job,assignment,tail;};
struct Choice {signed char c,d,free;};
struct Options {int radix;Choice pairs[4*MAXK][2];};
struct LocalMeta {int n,begin;};
struct System {
    Small *small;
    All *all;
    U *shifts,*shiftsC,*masks;
    Tail *tail;
    Byte *allowed;
    Job *jobs;
    Hit *hits,*survivors;
    unsigned long long *counters;
    int totalJobs,limit;
};
__constant__ Options options[2][MAXK+1];
__constant__ LocalMeta meta[AUX];
__constant__ int orderFast[FAST];
using OptionList=array<array<Options,MAXK+1>,2>;
OptionList choices() {
    OptionList list{};
    // kind=0 always means the four extreme pairs, stored at unit scale.
    for(int m:{0,1})for(int kind=0;kind<=MAXK;kind++){
        Options &o=list[m][kind];
        int k=max(1,kind);
        auto put=[&](int a,int b,int c,int d,bool free) {
            int i=o.radix++;
            for(int s:{0,1})o.pairs[i][s]={static_cast<signed char>(s?c:a),
                static_cast<signed char>(s?d:b),static_cast<signed char>(free)};
        };
        if(!m)put(k,k,-k,-k,true);   // invariant under swap
        else if(kind)put(0,k,0,-k,true); // invariant under c inversion
        for(int a=-k;a<=k;a++)for(int b=-k;b<=k;b++){
            if(max(abs(a),abs(b))!=k)continue;
            if(!kind && (!a || !b))continue;
            if(!m && a<b)put(a,b,b,a,false);
            if(m && a>0)put(a,b,-a,b,false);
        }
        assert(o.radix==(kind?4*k:2));
    }
    return list;
}
// The first digit with a nontrivial orbit fixes its orientation, except in
// mode 2 where both positive unequal tail exponents fix all symmetries.
__device__ __forceinline__ Choice next(int mode,int kind,int scale,
                    int& digits,int& signs,bool& fixed) {
    auto &o=options[mode==1][kind];
    int r=o.radix;
    int d=digits%r;digits/=r;
    bool use=fixed || o.pairs[d][0].free;
    Choice a=o.pairs[d][use?(signs&1):0];
    signs>>=use;fixed|=!use;
    a.c*=scale;a.d*=scale;
    return a;
}
__device__ __forceinline__ void angles(System sys,const Job& job,int number,
                                      int *c,int *d){
    int bits=job.size-(job.mode!=2),signs=number&((1<<bits)-1),digits=number>>bits;
    bool fixed=job.mode==2;
    #pragma unroll
    for(int j=0;j<FAST;j++)c[j]=d[j]=0;
    for(int i=0;i<job.size;i++){
        Small s=sys.small[job.ids[i]];
        Choice a=next(job.mode,s.kind&15,s.kind>>4,digits,signs,fixed);
        #pragma unroll
        for(int j=0;j<FAST;j++){
            int v=(s.log>>(5*j))&31;
            c[j]+=a.c*v;d[j]+=a.d*v;
        }
    }
    #pragma unroll
    for(int j=0;j<FAST;j++){
        int n=orderFast[j];
        c[j]=(c[j]+256*n)%n;d[j]=(d[j]+256*n)%n;
    }
}
__device__ __forceinline__ void record(System sys,int id,int a,int t) {
    auto h=atomicAdd(sys.counters,1ULL);
    if(h<MAXH)sys.hits[h]={id,a,t};
}
__device__ __forceinline__ U test(U mask,U word,int k) {
    return __funnelshift_r(mask,0u,word>>(5*k));
}
__global__ void sieve(System sys) {
    int base=0,upper=sys.totalJobs;
    while(base+1<upper){
        int mid=(base+upper)/2;
        if(sys.jobs[mid].block0<=int(blockIdx.x))base=mid;
        else upper=mid;
    }
    const Job &job=sys.jobs[base];
    int block=blockIdx.x-job.block0;
    int width=job.width, step=THREADS/width;
    int a=block%job.blocksA*width+threadIdx.x%width;
    int j=job.begin+block/job.blocksA*(step*STEPS);
    int t=j+threadIdx.x/width,end=min(job.end,j+step*STEPS);
    if(a>=job.count || t>=end)return;
    a+=job.skip;
    int c[FAST],d[FAST];
    angles(sys,job,a,c,d);
    if(job.mode!=2){
        U v[FAST];
        #pragma unroll
        for(int h=0;h<FAST;h++)
            v[h]=sys.masks[((job.mode*FAST+h)*32+c[h])*32+d[h]];
        #pragma unroll 4
        for(;t<end;t+=step) {
            U z=sys.shifts[t];
            U q=test(v[0],z,0)&test(v[1],z,1)&test(v[2],z,2)&test(v[3],z,3);
            if((q&test(v[4],z,4)&test(v[5],z,5)&1u))record(sys,base,a,t);
        }
    } else {
        for(;t<end;t+=step){
            U dc=sys.shiftsC[t],dd=sys.shifts[t];
            bool pass=true;
            #pragma unroll
            for(int h=0;h<FAST;h++){
                int n=orderFast[h];
                int x=c[h]+((dc>>(5*h))&31), y=d[h]+((dd>>(5*h))&31);
                if(x>=n)x-=n;if(y>=n)y-=n;
                if(!(sys.masks[(h*32+x)*32+y]&1u))pass=false;
            }
            if(pass)record(sys,base,a,t);
        }
    }
}

__global__ void finish(System sys,int n) {
    int id=blockIdx.x*blockDim.x+threadIdx.x;
    if(id>=n)return;
    Hit h=sys.hits[id];const Job &job=sys.jobs[h.job];
    int bits=job.size-(job.mode!=2),digits=h.assignment>>bits,signs=h.assignment&((1<<bits)-1);
    bool fixed=job.mode==2;
    Choice a[G];
    for(int i=0;i<job.size;i++){
        Small s=sys.small[job.ids[i]];
        a[i]=next(job.mode,s.kind&15,s.kind>>4,digits,signs,fixed);
    }
    Tail t=sys.tail[h.tail];
    for(int i=0;i<job.size;i++)
        if(sys.small[job.ids[i]].prime==sys.small[t.pos].prime)return;
    for(int j=FAST;j<sys.limit;j++) {
        int v=sys.all[t.pos].log[j];
        int c=t.c*v,d=t.d*v;
        for(int i=0;i<job.size;i++){
            v=sys.all[job.ids[i]].log[j];
            c+=a[i].c*v;d+=a[i].d*v;
        }
        auto M=meta[j];int m=M.n;
        c=(c+4096*m)%m;d=(d+4096*m)%m;
        if(!sys.allowed[M.begin+c*m+d])return;
    }
    auto pos=atomicAdd(sys.counters+1,1ULL);
    if(pos<MAXS)sys.survivors[pos]=h;
}

struct Run {
    I L,B;
    int first,last,minG,maxG;
    System sys{};
    vector<Power> powers;
    vector<Tail> tails;
    vector<int> Z{0},N{0};
    int offset[3]{};
    OptionList opts=choices();
    using Clock=chrono::steady_clock;
    Clock::time_point t0=Clock::now();
    double time() const {return chrono::duration<double>(Clock::now()-t0).count();}
    int batch=0;
    I trials=0,blocks=0,done=0,totalHits=0,totalKept=0;
    I planned[G+1][3]={},items[G+1][3]={};
    vector<Job> jobs;
    void init() {
        assert(L>0 && L<=B && B<=10000000000000000LL);
        assert(first>=0 && last>first && minG>=1 && maxG>=minG && maxG<=G);
        assert(FAST<=sys.limit && sys.limit<=AUX);
        int J=(int)sqrt((long double)B*2);
        while(I(J+1)*(J+1)<=2*B)++J;
        while(I(J)*J>2*B)--J;
        vector<Byte> composite(J+1);
        vector<int> x(J+1);
        for(int a=1;a*a<=J;a+=2)for(int b=2;a*a+b*b<=J;b+=2)x[a*a+b*b]=a;
        for(int p=2;p<=J;p++)if(!composite[p]){
            if(I(p)*p<=J)for(int j=p*p;j<=J;j+=p)composite[j]=1;
            if(p%4!=1)continue;
            int a=x[p],b=(int)sqrt(double(p-a*a));
            assert(a>0&&b>0&&a%2==1&&b%2==0&&a*a+b*b==p);
            int flex=p%8==1 && Wide(p)*p*p<=2*B;
            for(I v=p,k=1;v<=J;v*=p,k++){
                assert(k<=MAXK);
                powers.push_back({(int)v,p,(int)k,flex,a,b});
            }
        }
        sort(powers.begin(),powers.end(),[](Power a,Power b){return a.value<b.value;});
        for(auto u:powers){
            Z.push_back(Z.back()+u.flex);
            N.push_back(N.back()+u.flex*(u.k-1));
        }
        int np=powers.size();
        vector<Small> small(np);vector<All> all(np);
        vector<U> masks(2*FAST*32*32);
        vector<Byte> allowed;
        LocalMeta md[AUX];
        for(int h=0;h<AUX;h++){
            Circle M(primes[h]);
            int n=M.n;
            md[h]={n,(int)allowed.size()};
            allowed.insert(allowed.end(),M.allowed.begin(),M.allowed.end());
            if(h<FAST){
                assert(n==orders[h] && n<=32);
                for(int m:{0,1})for(int i=0;i<n;i++)for(int j=0;j<n;j++){
                    U mask=0;
                    for(int k=0;k<n;k++)if(M.allowed[(i+(1-m)*k)%n*n+(j+k)%n])mask|=U(1)<<k;
                    masks[((m*FAST+h)*32+i)*32+j]=mask;
                }
            }
            for(int i=0;i<np;i++){
                auto &u=powers[i];
                int l=M.exponent(u.x,u.y);
                all[i].log[h]=l;
                if(h<FAST)small[i].log|=U(l)<<(5*h);
            }
        }
        for(int i=0;i<np;i++){
            auto u=powers[i];
            small[i].kind=u.flex?u.k+16:16*u.k;
            small[i].prime=u.p;
            tails.push_back({i,u.k,u.k});
        }
        offset[1]=tails.size();
        for(int i=0;i<np;i++)if(powers[i].flex)tails.push_back({i,0,powers[i].k});
        offset[2]=tails.size();
        for(int i=0;i<np;i++)if(powers[i].flex)
            for(int j=1;j<powers[i].k;j++)tails.push_back({i,j,powers[i].k});
        assert((int)tails.size()==np+Z.back()+N.back());
        vector<U> shiftsC(tails.size()),shifts(tails.size());
        for(int i=0;i<int(tails.size());i++)for(int h=0;h<FAST;h++){
            auto t=tails[i];int l=all[t.pos].log[h];
            shiftsC[i]|=U(t.c*l%orders[h])<<(5*h);
            shifts[i]|=U(t.d*l%orders[h])<<(5*h);
        }
        cerr<<"init "<<J<<" powers "<<np<<" flexible "<<Z.back()<<" intermediate "<<N.back()<<endl;
        CUDA(cudaMemcpyToSymbol(options,&opts,sizeof(opts)));
        CUDA(cudaMemcpyToSymbol(meta,md,sizeof(md)));
        CUDA(cudaMemcpyToSymbol(orderFast,orders,sizeof(orders)));
        sys.small=upload(small);sys.all=upload(all);sys.tail=upload(tails);
        sys.shifts=upload(shifts);sys.shiftsC=upload(shiftsC);
        sys.masks=upload(masks);sys.allowed=upload(allowed);
        sys.jobs=device<Job>(MAXJ);sys.hits=device<Hit>(MAXH);sys.survivors=device<Hit>(MAXS);
        sys.counters=device<unsigned long long>(2);
        jobs.reserve(MAXJ);
        cerr<<"prepared "<<time()<<"s\n";
    }
    void print(Hit h) {
        const auto &j=jobs.at(h.job);
        assert(h.tail>=j.begin && h.tail<j.end);
        assert(h.assignment>=j.skip && h.assignment<j.skip+j.count);
        int bits=j.size-(j.mode!=2),digits=h.assignment>>bits,signs=h.assignment&((1<<bits)-1);
        bool fixed=j.mode==2;
        I e=powers[tails[h.tail].pos].value;
        for(int i=0;i<j.size;i++)e*=powers[j.ids[i]].value;
        assert(e>=L && e<=B);
        cout<<"hit "<<e;
        for(int i=0;i<j.size;i++){
            const auto &p=powers[j.ids[i]];
            auto &o=opts[j.mode==1][p.flex?p.k:0];
            int d=digits%o.radix;digits/=o.radix;
            bool use=fixed || o.pairs[d][0].free;
            auto a=o.pairs[d][use?(signs&1):0];
            signs>>=use;fixed|=!use;
            int scale=p.flex?1:p.k;
            cout<<" "<<p.p<<" "<<p.k<<" "<<int(a.c)*scale<<" "<<int(a.d)*scale;
        }
        assert(fixed && signs==0 && digits==0);
        Tail t=tails[h.tail];auto &p=powers[t.pos];
        cout<<" "<<p.p<<" "<<p.k<<" "<<t.c<<" "<<t.d<<"\n";
    }
    void flush() {
        if(jobs.empty())return;
        if(batch>=first && batch<last){
            double start=time();
            sys.totalJobs=jobs.size();
            CUDA(cudaMemcpy(sys.jobs,jobs.data(),jobs.size()*sizeof(Job),cudaMemcpyHostToDevice));
            CUDA(cudaMemset(sys.counters,0,2*sizeof(unsigned long long)));
            assert(blocks>0 && blocks<2147483647);
            sieve<<<(int)blocks,THREADS>>>(sys);
            CUDA(cudaGetLastError());
            unsigned long long out[2]={};
            CUDA(cudaMemcpy(out,sys.counters,sizeof(out),cudaMemcpyDeviceToHost));
            if(out[0]>MAXH){cerr<<"Primary overflow! "<<batch<<" "<<out[0]<<endl;abort();}
            if(out[0]){
                finish<<<(int)((out[0]+127)/128),128>>>(sys,out[0]);
                CUDA(cudaGetLastError());
                CUDA(cudaMemcpy(out,sys.counters,sizeof(out),cudaMemcpyDeviceToHost));
            }
            if(out[1]>MAXS){cerr<<"Secondary overflow! "<<batch<<" "<<out[1]<<endl;abort();}
            if(out[1]){
                vector<Hit> hits(out[1]);
                CUDA(cudaMemcpy(hits.data(),sys.survivors,out[1]*sizeof(Hit),cudaMemcpyDeviceToHost));
                for(auto h:hits)print(h);
            }
            done+=trials;totalHits+=out[0];totalKept+=out[1];
            cout<<"batch "<<batch<<" "<<jobs.size()<<" "<<blocks<<" "<<trials<<" "<<out[0]<<" "<<out[1]
                <<" "<<time()-start<<" "<<time()<<" "<<done<<endl;
        }
        trials=blocks=0;
        jobs.clear();batch++;
        if(batch>=last){cerr<<"stopped at batch "<<batch<<endl;exit(0);}
    }
    void add(Job job,int m,int a,int b,I M,int skip){
        int n=b-a;
        assert(M<2147483647 && M>=1 && n>=0);
        if(n==0)return;
        I Q=M*n;
        planned[job.size][m]+=Q;
        items[job.size][m]+=n;
        int width=1;while(width<M && width<THREADS)width*=2;
        int countA=(M+width-1)/width;
        int step=THREADS/width;
        I blocksHere=I(countA)*((n+step*STEPS-1)/(step*STEPS));
        if(jobs.size()>=MAXJ || trials+Q>BATCH || blocks+blocksHere>100000000)flush();
        assert(Q<=BATCH && blocksHere<100000000);
        job.mode=m;job.count=M;job.skip=skip;
        job.begin=a+offset[m];job.end=b+offset[m];
        job.width=width;job.blocksA=countA;job.block0=blocks;
        jobs.push_back(job);trials+=Q;blocks+=blocksHere;
    }
    int upper(I x) const {
        return (int)(upper_bound(powers.begin(),powers.end(),x,
            [](I v,const Power &p){return v<p.value;})-powers.begin());
    }
    void visit(Job& job,int level,int start,I K,I A,bool allFlex){
        I cap=B/K;
        for(int i=start;i<int(powers.size());i++){
            auto u=powers[i];I v=u.value;
            if(v*v>cap)break;
            if(K%u.p==0)continue;
            int g=level+1;assert(g<=G);
            I Q=K*v, M=A*(u.flex?8*u.k:4);
            job.ids[level]=i;job.size=g;
            I high=min(cap/v,2*Q-1),lo=(L-1)/Q;
            if(high>v && high>lo && g>=minG){
                int a=lo<=v?i+1:upper(lo), b=upper(high);
                if(b>a){
                    int delta=1<<level;
                    add(job,0,a,b,M/2-delta,delta);
                    int shift=allFlex && u.flex?delta:0;
                    add(job,1,Z[a],Z[b],M/2-shift,shift);
                    add(job,2,N[a],N[b],M,0);
                }
            }
            if(v*v<=cap/v && (g<maxG || maxG==G))visit(job,g,i+1,Q,M,allFlex&&u.flex);
        }
    }
    void execute(){
        cout<<"range "<<L<<" "<<B<<" layers "<<minG<<" "<<maxG<<" auxiliaries "<<sys.limit
            <<" first "<<first<<" last "<<last<<endl;
        init();Job j{};
        visit(j,0,0,1,1,true);flush();
        I total=0;
        for(int g=1;g<=G;g++)for(int m=0;m<3;m++)if(planned[g][m]){
            cout<<"plan "<<g+1<<" "<<m<<" "<<items[g][m]<<" "<<planned[g][m]<<"\n";
            total+=planned[g][m];
        }
        if(first==0)assert(total==done);
        cout<<"totals "<<batch<<" "<<total<<" "<<done<<" "<<totalHits<<" "<<totalKept<<" "<<time()<<endl;
    }
};
int main(int argc,char**argv) {
    if(argc<2) {
        cerr<<"Usage: edge_sieve B [L [first_batch [past_batch [auxiliary_count [min_prefix [max_prefix]]]]]]\n";return 1;
    }
    Run r;
    r.B=stoll(argv[1]);r.L=argc>2?stoll(argv[2]):1;
    r.first=argc>3?stoi(argv[3]):0;r.last=argc>4?stoi(argv[4]):2147483647;
    r.sys.limit=argc>5?stoi(argv[5]):AUX;
    r.minG=argc>6?stoi(argv[6]):1;r.maxG=argc>7?stoi(argv[7]):G;
    r.execute();
    return 0;
}
