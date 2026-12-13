// Count via norm representation multiplicities and residual gcds, independent of projection sieving.
#include <bits/stdc++.h>
using namespace std;
using W=__int128_t;
using I=long long;
int main(int argc, char**argv){
 int power=atoi(argv[1]); W B=1; for(int i=0;i<power;i++)B*=10;
 int A=1;while(W(A)*A*A*29<=B) A++;
 vector<int> multiplicity(A+1);
 // split primes only, possible primitive representations per norm = 2^(omega-1)
 vector<int> sf(A+1);
 for(int p=2;p<=A;p++) if(!sf[p]) for(int j=p;j<=A;j+=p)sf[j]=p;
 set<int> excluded={5,13,17,41,73,89,97,233,281,313,337,353,457,569,881,1153};
 vector<int> atom;
 I positions=0;
 for(int i=5;i<A;i+=4){
  int m=i, r=1;
  while(m>1){
   int p=sf[m];
   if(p%4!=1||excluded.contains(p)) {r=0;break;}
   r*=2;while(m%p==0)m/=p;
  }
  if(r){atom.push_back(i);multiplicity[i]=r/2;positions+=r/2;}
 }
 cerr<<"atoms "<<positions<<", norms "<<atom.size()<<endl;
 I count[7]={};
 #pragma omp parallel for schedule(dynamic,2) reduction(+:count[:7])
 for(int h=1;h<atom.size();h++){
  auto search=[&](auto&& self,I previous,int pos,int k,I mult)->void{
   for(int t=pos;t<atom.size();t++){
    I a=atom[t];if(W(a)*a*a*previous>B)return;
    if(gcd(previous,a)>1)continue;
    count[k]+=mult*multiplicity[a];
    if(k<6 && W(previous)*a*a*a*a<=B)self(self,previous*a,t+1,k+1,mult*multiplicity[a]);
   }
  };
  I n=atom[h];
  for(int l=0;l<h && W(atom[l])*n*n*n<=B;++l){
   I m=atom[l];if(gcd(m,n)>1)continue;
   I mult=multiplicity[m]*multiplicity[n];count[2]+=mult;
   if(W(m)*n*n*n*n<=B)search(search,m*n,h+1,3,mult);
  }
 }
 for(int j=2;j<=6;j++)cout<<j<<" "<<count[j]<<endl;
}
