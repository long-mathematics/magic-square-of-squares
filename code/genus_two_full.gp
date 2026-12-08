\\ Full 2-descent on the two mixed elliptic covers.
\\ Run with gp -fq -s 256M code/genus_two_full.gp
check(ok,msg)=if(!ok,error(msg));
pa=y^3-y+1; pb=y^3-y^2+y-2;
cp=polcompositum(pa,pb,1)[1]; K=bnfinit(cp[1],1);
a=cp[2]; b=(1-cp[3]-cp[3]^2)/2;
A=x^2+a*x+a^2-1; B=2*x^2+(2*b-3)*x+2*b^2-3*b-2;
check((x-a)*A==x^3-x+1 && (x-b)*B==2*x^3-3*x^2-2*x+4,"quadratic factors");
J0=poldisc(A); J2=poldisc(B); J1=poldisc(A-B)-J0-J2;
DD=J1^2-4*J0*J2;
check(K.no==1 && bnfcertify(K) && K.sign==[1,4],"base field certification");
Dpol=rnfequation(K,x^2-DD,1); L=bnfinit(Dpol[1],1);
q0=Dpol[2]; sq=Mod(x,L.pol)-Dpol[3]*q0;
inc(w)=subst(lift(w),y,q0);
check(polisirreducible(L.pol) && L.sign==[2,8] && sq^2==inc(DD),"quadratic extension");
check(abs(L.disc)==abs(K.disc)^2*2^18,"relative discriminant norm");
prs=[2,5,23,83]; bas=concat(apply(p->idealprimedec(K,p),prs));
check([bas[1].f,bas[2].f]==[3,6] && bas[1].e==1 && bas[2].e==1,"dyadic degrees");
check(#idealprimedec(L,2)==2 && vecmin(apply(P->P.e,idealprimedec(L,2)))==2,"ramified places");
check(vecmin(apply(w->nfhilbert(K,w,DD,bas[1]),K.fu))==-1,"unit non-norm");
print("Certified base class number one. Two ramified primes and a non-norm unit.");
\\ The L bnf is only a source of witnesses. Verify the ideals and squareclass independence.
gen(P)={
  my(w=nfbasistoalg(L,bnfisprincipal(L,P,3)[2]));
  check(idealhnf(L,w)==idealhnf(L,P),"prime generator"); w
};
localdata(P)=[P,gen(P),idealstar(L,idealpow(L,P,if(P.p==2,2*(P.e)+1,1)),2,2)];
bits(w,h)={my(v=nfeltval(L,w,h[1]),u=w/h[2]^v);concat([v%2],Vec(ideallog(L,u,h[3]))%2)};
encode(w,Z)=concat(apply(h->bits(w,h),Z))~;
columns(V,Z)=Mod(Mat(apply(w->encode(w,Z),V)),2);
over(P)=select(T->nfeltval(L,inc(nfbasistoalg(K,P[2])),T)>0,idealprimedec(L,P.p));
ZZ=apply(P->apply(localdata,over(P)),bas);
check(#concat(ZZ)==24 && #bas==17,"support size");
for(i=1,#bas,check(sum(j=1,#ZZ[i],my(Q=ZZ[i][j][1]);Q.e*Q.f)==2*bas[i].e*bas[i].f,"local degree sum"));
for(i=1,#L.fu,check(idealhnf(L,L.fu[i])==matid(18),"unit"));
S=concat(concat([Mod(-1,L.pol)],L.fu),apply(h->h[2],concat(ZZ)));
SM=apply(Z->columns(S,Z),ZZ);
check(#S==34 && matrank(matconcat(SM~))==34,"independent global classes");
print("34 independent squareclasses supported at 24 primes.");
\\ The search supplies lower bounds on local dimensions. Reaching the theoretical
\\ dimensions certifies completeness. A failed search raises an error.
getlocal(i,R,theta)={
  my(P=bas[i],Z=ZZ[i],p=P.p,w=nfbasistoalg(K,P[2]),r=#Z+if(p==2,P.f,0),
     C=Mat(Mod(encode(-theta,Z),2)),xx,yy,d,m,U,pr,zz0,near=i==2 && nfeltval(K,R,P)==1);
  if(near,pr=nfmodprinit(K,P);zz0=nfmodprlift(K,sqrt(nfmodpr(K,R^2*DD/64,pr)),pr));
  for(j=1,100000,
    if(matrank(C)==r,break);
    d=random(6)-1; if(j%3==1,d=0);
    U=nfbasistoalg(K,vector(9,k,random(if(p==2,16,p)))~);
    xx=R*w^d*U;
    if(j%5==2,xx=R*(-J1/2+w^d*U));
    if(j%5==3,xx=R*w^(random(7)-3)*U);
    if(near && j%2==0,xx=-R*J1/2+4*(zz0+2*U));
    yy=xx*(xx^2+R*J1*xx+R^2*J0*J2);
    if(yy && nfislocalpower(K,P,yy*p^20,2),
      m=concat(C,Mod(encode(inc(xx)-theta,Z),2));
      if(matrank(m)>matrank(C),C=m)));
  check(matrank(C)==r,"incomplete local basis"); C
};
realbits(w)=Mod(apply(s->if(s<0,1,0),Vec(nfeltsign(L,w))),2);
run(t0,expected)={
  my(R=subst(A*B,x,t0),theta=inc(R)*(-inc(J1)+sq)/2,locs,M,V,X0,Y0,dyadic,realrow,realgen);
  check(denominator(nfalgtobasis(K,J1))==1,"integral J1");
  for(i=1,4,check(#setminus(Set(Vec(idealfactor(K,[R,J0,J2,DD][i])[,1])),Set(bas))==0,"bad support"));
  X0=J2*subst(A,x,t0)^2;
  Y0=J2*subst(A,x,t0)*subst(deriv(subst(A,x,t0)^2*B-R*A),x,t0);
  check(Y0^2==X0*(X0^2+R*J1*X0+R^2*J0*J2),"known point");
  check(matrank(columns([-theta,inc(X0)-theta],concat(ZZ)))==2,"independent Kummer images");
  locs=vector(#bas,i,getlocal(i,R,theta));
  M=matconcat(vector(#bas,i,matker(locs[i]~)~*SM[i])~); V=matker(M);
  check(lift(realbits(-theta))==[0,0],"both real roots negative");
  realgen=realbits(inc(-R*J1/2)-theta);
  check(hammingweight(lift(realgen))==1,"real generator");
  realrow=matker(Mat(realgen))~*Mat(apply(w->realbits(w)~,S));
  check(matrank(realrow*V)==0,"real constraint redundant");
  dyadic=matrank(matconcat([SM[1];SM[2]])*V);
  check(#V==expected && dyadic==5,"descent dimensions");
  print("t0 = ",t0,", local dimensions ",apply(m->matrank(m),locs));
  print("Constraint rank ",matrank(M),", global dimension ",#V,", dyadic image ",dyadic,", rank in [1,",#V-1,"].");
};
setrand(1);
run(-2,7);
run(1/2,6);
