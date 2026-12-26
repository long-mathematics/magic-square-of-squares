// Independent check for the ratio 5/4 window through 40000.
// Accepts no modular hit even with repeated prime labels across the three terms.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
using Z=long long;
using Wide=__int128;
Z inv(Z a,Z n){
    Wide u=0,v=1;
    Z x=n;
    while(a){
        Z t=x/a;
        x-=t*a;swap(a,x);
        u-=t*v;swap(u,v);
    }
    assert(x==1);
    return (u%n+n)%n;
}
int main(){
    constexpr int bound=40000;
    vector<bool> composite(bound+1);
    vector<int> primes;
    for(int p=2;p<=bound;++p){
        if(composite[p])continue;
        for(int j=p+p;j<=bound;j+=p)composite[j]=true;
        if(p%16!=1)continue;
        vector<bool> square(p),fourth(p);
        for(int i=1;i<p;i++)square[i*i%p]=true;
        for(int i=1;i<p;i++)if(square[i])fourth[i*i%p]=true;
        for(int t=2;t<p-1;++t)if(fourth[t]&&fourth[t+1]&&fourth[p+1-t]){
            primes.push_back(p);
            break;
        }
    }
    assert(primes.size()==515 && primes.front()==113);
    vector<int> blocks=primes;
    for(int a:primes)for(int b:primes)
        if(a<=b && a*b<=bound)blocks.push_back(a*b);
    assert(blocks.size()==520);
    Z jobs=0,hits=0;
    #pragma omp parallel for schedule(dynamic) reduction(+:jobs,hits)
    for(int h=0;h<(int)blocks.size();h++){
        int n=blocks[h];
        Z m=Z(n)*n*n*n;
        auto mult=[m](Z a,Z b)->Z{return Wide(a)*b%m;};
        auto sq=[&](Z a){return mult(a,a);};
        // For a composite block use it as anchor. Otherwise take the largest prime.
        for(Z r=1;r<n-r;++r)if((r*r+1)%n==0){
            ++jobs;
            Z I=r;
            for(Z d=n;d<m;d*=n){
                Z digit=(Wide(I)*I+1)/d%n;
                I+=d*((n-digit)*inv(2*I%n,n)%n);
            }
            assert(sq(I)==m-1);
            vector<Z> pairs,previous;
            for(int q:blocks){
                if(5*q<4*n || 4*q>5*n || gcd(q,n)>1)continue;
                if(!composite[n] && (q>n || composite[q]))continue;
                assert(!composite[q]);
                int a=0,b=0;
                for(b=1;b*b<q;++b){
                    a=int(sqrt(q-b*b));
                    if(a*a+b*b==q)break;
                }
                assert(a*a+b*b==q);
                vector<Z> w;
                for(Z y:{b,-b}){
                    Z t=(a+mult(y,I)+m)%m;
                    Z z=mult(sq(t),inv(q,m));
                    w.push_back(sq(sq(z)));
                    for(Z other:previous)pairs.push_back(mult(w.back(),other));
                }
                previous.insert(previous.end(),w.begin(),w.end());
            }
            // Keep the full residue and both signs in a direct address prefilter.
            constexpr int N=1<<20;
            vector<unsigned char> possible(N);
            vector<Z> exact;
            for(Z a:pairs)for(Z v:{a,m-a}){
                possible[v%N]=1;
                exact.push_back(v);
            }
            sort(exact.begin(),exact.end());
            for(size_t i=0;i<pairs.size();++i){
                Z x=pairs[i];
                for(size_t j=0;j<=i;++j){
                    Z y=pairs[j],sum=x+y,diff=x-y;
                    if(sum>=m)sum-=m;
                    if(diff<0)diff+=m;
                    if(possible[sum%N] && binary_search(exact.begin(),exact.end(),sum))++hits;
                    if(possible[diff%N] && binary_search(exact.begin(),exact.end(),diff))++hits;
                }
            }
        }
    }
    printf("%lld roots, %lld hits\n",jobs,hits);
    return jobs==523 && hits==0 ? 0 : 1;
}
