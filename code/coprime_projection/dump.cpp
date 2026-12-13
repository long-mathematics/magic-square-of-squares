// Export the exact tables for the independently written Python checker.
#define main entry_for_projection
#include "check_coprime_projection.cpp"
#undef main

int main() {
    Sieve s(48);
    for(int p=5;p<=2000;p+=4)if(prime(p) && exclude(p))cout<<p<<" ";
    cout<<"\n";
    for(int d:{0,1}) {
        auto M=maps(d);
        cout<<M.size()<<"\n";
        for(auto &m:M){
            for(auto v:m)for(int x:v)cout<<x<<" ";
            cout<<"\n";
        }
        for(int k=2;k<=6;k++){
            cout<<s.sets[d][k].size()<<"\n";
            for(auto t:s.sets[d][k]){
                for(int i=0;i<k;i++)cout<<t.c[i]<<" ";
                cout<<"\n";
            }
        }
    }
    for(int j=0;j<48;j++){
        auto &C=s.data[j];
        cout<<C.p<<"\n";
        for(int a:C.logdir)cout<<a<<" ";
        cout<<"\n";
        for(int d:{0,1}){
            auto &table=s.tables[d][j];
            for(int a=0;a<C.n;a++)for(int b=0;b<C.n;b++)
                cout<<table.get(a+WIDTH*b)<<" ";
            cout<<"\n";
        }
    }
}
