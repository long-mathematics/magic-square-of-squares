// Check the arrays copied back from the GPU before the search.
// Compile in the same directory as edge_sieve.cu.
#define main search_main
#include "edge_sieve.cu"
#undef main
#include <map>
template<typename T> vector<T> copyback(const T* device_address, size_t count) {
    vector<T> a(count);
    CUDA(cudaMemcpy(a.data(),device_address,count*sizeof(T),cudaMemcpyDeviceToHost));
    return a;
}
int powerMod(int a, int k, int p) {
    int x=1;
    while(k){
        if(k%2)x=x*a%p;
        a=a*a%p;k/=2;
    }
    return x;
}
Point mul(Point a,Point b,int p) {
    return {(a[0]*b[0]+p*p-a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p};
}
Point unit(const Power& w,int p) {
    // Phi(pi)=(pi^2/p_pi)^2
    Point a{w.x%p,w.y%p};
    int i=powerMod(w.p%p,p-2,p);
    Point v=mul(mul(a,a,p),{i,0},p);
    return mul(v,v,p);
}
bool equal_sign(Point a,Point b,int p){
    return a==b || ((a[0]+b[0])%p==0 && (a[1]+b[1])%p==0);
}
void audit_choices() {
    OptionList out;
    CUDA(cudaMemcpyFromSymbol(&out,options,sizeof(out)));
    int cells=0;
    for(int m:{0,1})for(int j=0;j<=MAXK;j++){
        int k=max(1,j);
        auto &u=out[m][j];
        set<Point> expected,observed;
        for(int a=-k;a<=k;a++)for(int b=-k;b<=k;b++)
            if(max(abs(a),abs(b))==k && (j || a*b))expected.insert({a,b});
        for(int h=0;h<u.radix;h++){
            for(int flag:{0,1}){
                auto v=u.pairs[h][flag];auto t=u.pairs[h][!flag];
                int a=v.c,b=v.d;
                assert(observed.insert({a,b}).second);
                bool free=m?!a:a==b;
                assert(bool(v.free)==free && free==(h==0 && (!m || j)));
                Point mirror=m?Point{-a,b}:Point{b,a};
                assert((mirror==(free?Point{a,b}:Point{t.c,t.d})));
                cells++;
            }
        }
        assert(expected==observed);
    }
    cout<<"verified "<<cells<<" digit entries\n";
}
int main(int argc,char **argv) {
    assert(argc==2);
    Run r;r.L=1;r.B=stoll(argv[1]);r.first=0;r.last=1;r.minG=1;r.maxG=G;r.sys.limit=AUX;
    r.init();
    auto &s=r.sys;
    audit_choices();
    int nP=r.powers.size(),last=0;
    int j=int(sqrt(2.L*r.B))+2;
    vector<int> sp(j+1);
    for(int i=2;i<=j;i++)if(!sp[i])
        for(int t=i;t<=j;t+=i)if(!sp[t])sp[t]=i;
    int ix=0;
    for(int t=5;I(t)*t<=2*r.B;t+=4){
        int p=sp[t],q=t,k=0;
        while(q%p==0){q/=p;++k;}
        if(p%4!=1 || q!=1)continue;
        auto v=r.powers.at(ix++);
        assert(v.value==t && v.p==p && v.k==k);
        assert(v.x%2 && v.y%2==0 && v.x>0 && v.y>0 && v.x*v.x+v.y*v.y==p);
        assert(v.flex==(p%8==1 && Wide(p)*p*p<=2*r.B));
        last=t;
    }
    assert(ix==nP);
    auto sm=copyback(s.small,nP);
    auto table=copyback(s.all,nP);
    LocalMeta md[AUX];int ord[FAST];
    CUDA(cudaMemcpyFromSymbol(md,meta,sizeof(md)));
    CUDA(cudaMemcpyFromSymbol(ord,orderFast,sizeof(ord)));
    for(int i=0;i<nP;i++){
        auto v=r.powers[i];
        assert(sm[i].prime==v.p);
        assert(int(sm[i].kind%16)==v.k*v.flex && int(sm[i].kind/16)==(v.flex?1:v.k));
    }
    int allowed_count=0;
    set<int> rs;
    for(int h=0;h<AUX;h++){
        int p=primes[h];
        assert(p>2 && p%4==3 && rs.insert(p).second);
        for(int i=2;i<p;i++)assert(p%i!=0);
        int n=(p+1)/4;
        assert(n==md[h].n && md[h].begin==allowed_count);
        allowed_count+=n*n;
        if(h<FAST)assert(n==ord[h]);
    }
    auto cells=copyback(s.allowed,allowed_count);
    auto masks=copyback(s.masks,2*FAST*32*32);
    I shiftsChecked=0;
    for(int h=0;h<AUX;h++){
        int p=primes[h],n=md[h].n;
        int a=0;while(a<nP && table[a].log[h]!=1)++a;
        assert(a<nP);
        Point one=unit(r.powers[a],p);
        vector<Point> gen{{1,0}};
        for(int i=1;i<n;i++){
            Point v=mul(gen.back(),one,p);
            assert(!equal_sign(v,{1,0},p));
            gen.push_back(v);
        }
        assert(equal_sign(mul(gen.back(),one,p),{1,0},p));
        for(int i=0;i<nP;i++){
            auto v=r.powers[i];
            int u=table[i].log[h];
            assert(u<n && equal_sign(gen[u],unit(v,p),p));
            if(h<FAST)assert(((sm[i].log>>(5*h))&31)==U(u));
        }
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            bool ok=true;
            int a=gen[i][1],b=gen[j][1];
            for(int t:{a+b,a-b,-a+b,-a-b}){
                int y=(1+(t+2*p)*((p+1)/2))%p;
                if(powerMod(y,(p-1)/2,p)>1)ok=false;
            }
            assert(cells[md[h].begin+i*n+j]==ok);
            if(h<FAST)for(int z=0;z<n;z++)for(int mode:{0,1}){
                int row=mode?i:(i-z+n)%n,col=(j-z+n)%n;
                U mask=masks[((mode*FAST+h)*32+row)*32+col];
                assert(((mask>>z)&1u)==ok);++shiftsChecked;
            }
        }
    }
    int nt=r.tails.size();
    auto ts=copyback(s.tail,nt);
    auto c=copyback(s.shiftsC,nt),d=copyback(s.shifts,nt);
    int t=0;
    for(int m=0;m<3;m++){
        assert(t==r.offset[m]);
        for(int i=0;i<nP;i++){
            auto u=r.powers[i];
            if(m && !u.flex)continue;
            int a=m==0?u.k:(m==1?0:1),b=m==2?u.k:a+1;
            for(int h=a;h<b;h++){
                auto v=ts.at(t);
                assert(v.pos==i && v.c==h && v.d==u.k);
                for(int j=0;j<FAST;j++){
                    int z=table[i].log[j],n=ord[j];
                    assert(((c[t]>>(5*j))&31)==U((z*h)%n));
                    assert(((d[t]>>(5*j))&31)==U((z*u.k)%n));
                }
                t++;
            }
        }
        for(int i=0;i<=nP;i++){
            int rel=m==0?i:m==1?r.Z[i]:r.N[i];
            int j=r.offset[m]+rel;
            assert(j>=r.offset[m] && j<=t);
            if(j<t)assert(ts[j].pos>=i);
            if(j>r.offset[m])assert(ts[j-1].pos<i);
        }
    }
    assert(t==nt);
    cout<<"powers "<<nP<<" last "<<last<<" logarithms "<<I(nP)*AUX
        <<" local cells "<<allowed_count<<" shift bits "<<shiftsChecked<<" tails "<<t<<endl;
    return 0;
}
