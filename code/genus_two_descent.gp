\\ Exact squareclass certificates for the genus-two curve. Run with
\\ gp -q -f code/genus_two_descent.gp
\\ All field elements use the variable y. The curve variable is x.
check(b,msg) = if(!b,error(msg));
f(x)=8*x^3-12*x^2+4*x-1;
g(x)=16*x^3-12*x^2-4*x-1;
H(t)=t^3-t+1;
G(t)=2*t^3-3*t^2-2*t+4;
F=[y^3-y-1,y^3-y^2+y-2];
K=vector(2,i,bnfinit(F[i],1));
a=Mod(y,F[1]); b=Mod(y,F[2]);
T=[(1+a)/2,(1+b+b^2)/4];
U=[[a,-5*(a-2)],[b-1,2*b,5*(b+1)]];
check(f(T[1])==0 && g(T[2])==0,"roots");
check(poldisc(f(x)*g(x))==2^32*5^4*23*83,"discriminant");
check(vector(2,i,K[i].disc)==[-23,-83],"field discriminants");
check(polresultant(H(x),G(x))==-25,"resultant");
check(-f((1-x)/2)==H(x) && -g((1-x)/2)==G(x),"substitution");
elt(i,m)=prod(j=1,#U[i],U[i][j]^bittest(m,j-1));
locsq(i,w)={my(D=idealprimedec(K[i],2));prod(j=1,#D,nfislocalpower(K[i],D[j],w,2))};
{
for(i=1,2,
  check(bnfcertify(K[i])==1 && K[i].no==1,"class group");
  check(#idealprimedec(K[i],2)==i && #idealprimedec(K[i],5)==2,"splitting");
  for(m=1,2^#U[i]-1,
    check(issquare(norm(elt(i,m))),"norm");
    check(!locsq(i,elt(i,m)),"dyadic restriction"));
  print("Field ",i,": class number 1, all ",2^#U[i]," products distinct at 2.")
)}
normclass(i,r)={my(u=(r-T[i])/(-T[i]));u*norm(u)};
pts=[1,1/2,3/2]; ords=[1,2,10];
bits=[[1,1],[0,3],[3,6]];
roots=[[1-a,1-b],[1-a^2,-b^2+b-1],[1+a-a^2,1+b-b^2]];
{
for(j=1,3,
  check(f(pts[j])*g(pts[j])==ords[j]^2,"rational point");
  for(i=1,2,
    check(normclass(i,pts[j])==elt(i,bits[j][i])*roots[j][i]^2,"descent image")))
}
check(matrank(Mod([1,0,1;0,0,1;1,1,0;0,1,1;0,0,1],2))==3,"lower bound");
print("Global images: 10100, 00110, 11011. Independent over F2.");
\\ Direct dyadic classification in the first field. a^3 = a+1.
mod4sq(w)={my(q=nfalgtobasis(K[1],w));for(m=0,7,my(v=sum(j=0,2,bittest(m,j)*a^j));if((q-nfalgtobasis(K[1],v^2))%4==[0,0,0]~,return(1)));0};
{
for(j=1,5,
  my(w=[a,1+a,2+3*a,3+a,1+2*a][j],m=[1,1,2,0,2][j]);
  check(select(n->mod4sq(w*elt(1,n)),[0..3])==[m],"first-field residue"))
}
print("First-field residues checked.");
\\ Companion note: the second field, relative to the point t=1.
beta=(1-b-b^2)/2;
W(t)=(t-beta)*H(t);
check(G(beta)==0,"second cubic");
known=[-2,-1,0,1,3,5,1/2];
masks=[6,1,3,0,1,0,5];
sqrtw=[(1+b-b^2)/2,1-b,(-1+b-b^2)/2,-1,-5*b-5,11-22*b,-b/4];
{
for(j=1,#known,
  my(t=known[j]);
  check(issquare(H(t)*G(t)),"known point");
  check(W(t)==W(1)*elt(2,masks[j])*sqrtw[j]^2,"second-field square witness"))
}
check(select(t->H(t)*G(t)/4%8==1,vector(8,i,2*i-2))==[0,14],"even disks");
check(vecmin(vector(8,i,(H(2*i-1)*G(2*i-1))%8))==1 && vecmax(vector(8,i,(H(2*i-1)*G(2*i-1))%8))==1,"odd disks");
check(nfeltval(K[2],beta,idealprimedec(K[2],2)[2])==1,"quadratic prime");
Hs(t)=t^3-4*t+8;
Gs(t)=t^3-3*t^2-4*t+16;
{
for(i=1,4,
  my(j=2*i-1,M=2^(j+3),A=select(t->(Gs(t)-2^j*Hs(t))%M==0,vector(M/2,k,2*k-1)));
  check(A==[[1,39,15,175][i]],"half-integral disk"))
}
print("Second-field witnesses, integral disks and four half-integral disks checked.");
quit;
