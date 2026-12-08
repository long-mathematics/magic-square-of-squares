\\ Joint division by two on the cubic elliptic lifts.
\\ Run gp -fq -s 128M code/genus_two_joint_sieve.gp
check(ok,msg)=if(!ok,error(msg));
H(t)=t^3-t+1;
G(t)=2*t^3-3*t^2-2*t+4;
cp=polcompositum(H(x),4*G(x/2),1)[1];
L=bnfinit(cp[1],1); alpha=cp[2]; beta=cp[3]/2;
check(poldegree(L.pol)==9 && H(alpha)==0 && G(beta)==0,"compositum");
check(L.no==1 && L.sign==[1,4] && bnfcertify(L)==1,"class group and units");
sortpr(V)=vecsort(V,P->P.f);
l2=sortpr(idealprimedec(L,2)); l5=sortpr(idealprimedec(L,5));
check(apply(P->[P.e,P.f],l2)==[[1,3],[1,6]],"dyadic decomposition");
check(apply(P->[P.e,P.f],l5)==[[1,1],[1,2],[1,2],[1,2],[1,2]],"5 decomposition");
gen(P)=nfbasistoalg(L,bnfisprincipal(L,P,3)[2]);
localdata(P)=[P,gen(P),idealstar(L,idealpow(L,P,if(P.p==2,3,1)),2,2)];
bits(w,h)={my(v=nfeltval(L,w,h[1]),u=w/h[2]^v);concat([v%2],Vec(ideallog(L,u,h[3]))%2)};
encode(w,Z)=concat(apply(h->bits(w,h),Z))~;
columns(V,Z)=Mod(Mat(apply(w->encode(w,Z),V)),2);
emb(w)=subst(lift(w),y,if(side==1,al,2*al));
vecbits(h)=vector(#D,k,bittest(h,k-1))~;
\\ Abscissas of local points, ordered by places above 2, then 5.
samples()={
 if(side==1,
   return(if(t0==1/2,
    [[(75*a^2+175*a-25)/4,(375*a^2+1625)/4,(-875*a^2+375*a-1000)/4,(-10*a^2-15*a-10)/4],
     [-7-6*a],[-5*a/2,(-5+5*a)/8]],
    [[300*a^2+1200*a+1200,220*a^2+160*a+120,-600*a^2-600*a-100,-32*a^2-12*a+40],
     [-7-6*a],[-5*a,(-5+5*a)/4]])));
 if(t0==1/2,
   [[(-3+3*a)/16],[(-1-a)/8,(1-a)/16],[-13-4*a],[-5/2,5*a/2]],
   [[(1-a)/4],[-1+a,(2-a)/2],[-13-4*a],[-5*a/4,(-10+5*a)/4]])
};
constraint(i)={
 my(z=Z[i],A=columns(apply(u->emb(u)-et0,U[i]),z));
 for(j=1,#U[i],check(nfislocalpower(K,places[i],subst(B,x,U[i][j]),2),"local point"));
 check(matrank(A)==#z-1+if(places[i].p==2,places[i].f,0),"local dimension");
 matker(A~)~*columns(S,z)
};
setup(k,t)={
 side=k; t0=t;
 K=bnfinit(if(k==1,H(y),4*G(y/2)),1);
 a=Mod(y,K.pol)/k; al=if(k==1,alpha,beta); r=if(k==1,beta,alpha);
 F=if(k==1,G(x),H(x)); d=(t-a)*subst(F,x,t); c=d*subst(F,x,a);
 B=x^3+d*subst(deriv(F),x,a)*x^2+d*c*subst(deriv(deriv(F)),x,a)*x/2+d*c^2*polcoef(F,3);
 et0=emb(c)/(r-al);
 check(sum(i=0,3,emb(polcoef(B,i))*et0^i)==0,"descent root");
 E=ellinit([0,polcoef(B,2),0,polcoef(B,1),polcoef(B,0)],K);
 T=[c/(t-a),d*c/(t-a)^2]; check(ellisoncurve(E,T),"base lift");
 my(bad=idealfactor(K,poldisc(B)));
 for(i=1,matsize(bad)[1],if(!setsearch([2,5],bad[i,1].p),check(bad[i,2]==1,"odd discriminant")));
 places=concat(sortpr(idealprimedec(K,2)),sortpr(idealprimedec(K,5)));
 W=concat(if(k==1,[l2],[[l2[1]],[l2[2]]]),[select(P->nfeltval(L,al-3,P)>0,l5),select(P->nfeltval(L,al-3,P)<=0,l5)]);
 check(apply(v->apply(P->P.f,v),W)==if(k==1,[[3,6],[1,2],[2,2,2]],[[3],[6],[1,2],[2,2,2]]),"relative places");
 check(nfeltval(K,a-3,places[#places-1])>0,"linear prime at 5");
 Z=apply(v->apply(localdata,v),W);
 S=concat(concat([Mod(-1,L.pol)],L.fu),apply(gen,if(k==1,concat(l2,l5),l5)));
 U=samples();
 if(t==1/2,check(encode(emb(T[1])-et0,apply(localdata,l2))!=0,"nontrivial base class"));
 my(M=matconcat(vector(#W,i,constraint(i))~),V=matker(M));
 D=vector(#V,j,prod(i=1,#S,S[i]^lift(V[i,j])));
 check(#D==if(k==1,5,3) && matrank(M)==7,"global dimensions");
 basis=vector(9,j,al^((j-1)%3)*r^((j-1)\3));
 toM=Mat(apply(w->nfalgtobasis(L,w),basis))^-1;
 print("t0=",t," field ",k,", ",#S," candidate generators, kernel dimension ",#D)
};
\\ Elementary cubic tests, with infinity coded by p.
preres(p)={
 my(I=List(),roots=concat(Vec(polrootsmod(H(x),p)),Vec(polrootsmod(G(x),p))));
 for(j=0,p,
   my(t=Mod(j,p),h=if(j==p,1,H(t)),g=if(j==p,2,G(t)),ok=1);
   if(!issquare(Mod(h*g,p)),next);
   for(k=1,#roots,my(v=roots[k]);
     if(!issquare(if(j==p,1,t-v)*if(h,h,g)*(t0-v)*H(t0)),ok=0));
   if(ok,listput(I,j)));
 Vec(I)
};
redD(v,aa,rr)={my(z=toM*nfalgtobasis(L,v));sum(k=1,9,z[k]*aa^((k-1)%3)*rr^((k-1)\3))};
liftzz(z,p)={my(v);if(mapisdefined(lookup,z,&v),v,-1)};
atplace(p,P,I)={
 my(m=nfmodprinit(K,P),aa=nfmodpr(K,a,m),u=ffgen(aa),rq=polrootsmod(F,aa),q=p^P.f,N=2^#D);
 if(!#rq || P.f>2,return(vector(N,j,I)));
 lookup=Map();for(j=0,p-1,mapput(lookup,u*0+j,j));
 my(A=apply(w->nfmodpr(K,w,m),E[1..5]),e=ellinit(A),tpt=apply(w->nfmodpr(K,w,m),T),cc=nfmodpr(K,c,m));
 check(cc!=0 && e.disc!=0 && ellisoncurve(e,tpt),"good reduction");
 my(rts=apply(rr->cc/(rr-aa),rq),tab=vector(N,j,List()),DD=matrix(#rq,#D,k,h,redD(D[h],aa,rq[k])));
 for(k=1,#rq,for(h=1,#D,check(DD[k,h]!=0,"unit away from 2 and 5");DD[k,h]=!issquare(DD[k,h])));
 for(j=0,q,
   my(xx=sum(k=1,P.f,(j\p^(k-1)%p)*u^(k-1)),yy=xx^3+A[2]*xx^2+A[4]*xx+A[5]);
   if(j!=q && !issquare(yy),next);
   my(Q=if(j==q,[0],[xx,sqrt(yy)]),mask=vector(#rq,k,if(j==q,0,!issquare(if(xx==rts[k],3*xx^2+2*A[2]*xx+A[4],xx-rts[k]))))~);
   for(s=1,2,
     my(UU=elladd(e,tpt,ellmul(e,Q,2*(-1)^s)),ii);
     if(#UU==1,ii=liftzz(aa,p),if(!UU[1],ii=p,ii=liftzz(aa+cc/UU[1],p)));
     if(!setsearch(I,ii),next);
     for(h=0,N-1,if((DD*vecbits(h)-mask)%2==0,listput(tab[h+1],ii)))));
 apply(v->Set(Vec(v)),tab)
};
sieve(p)={
 my(I=preres(p),V=vector(2^#D,j,I),pr=idealprimedec(K,p));
 for(i=1,#pr,my(h=atplace(p,pr[i],I));V=vector(2^#D,j,setintersect(V[j],h[j])));
 V
};
primesUsed=[19,43,79,97,101,107];
firstlocal()={
 my(v=places[1],aux=[Z[1][2]],lin=303/2);
 check((4*G(lin))%1024==0 && nfeltval(L,emb(c/(lin-a))-et0,l2[2])==-2,"torsion approximation");
 check(nfeltval(K,d,v)==-2 && nfeltval(K,c,v)==-2 && nfeltval(K,T[2],v)==-2,"first model");
 my(A=columns([emb(T[1])-et0,emb(c/(lin-a))-et0],aux),M=columns(D,aux));
 select(h->matrank(matconcat([A,M*vecbits(h)]))==matrank(A),[0..31])
};
secondlocal()={
 my(v=places[1],BB=4096*subst(B,x,x/16-c/a),M=columns(D,Z[1]));
 check(nfeltval(K,a,v)==-1 && nfeltval(K,d,v)==-3 && nfeltval(K,c,v)==-6,"second model");
 for(j=0,3,check(nfeltval(K,polcoef(BB,j)-[1,1,0,1][j+1],v)>=2,"model mod 4"));
 select(h->M*vecbits(h)==0,[0..7])
};
run(t,extended=0)={
 setup(1,t);
 my(L1=if(t==1/2,firstlocal(),[]),A=apply(sieve,primesUsed));
 setup(2,t);
 my(L2=if(t==1/2,secondlocal(),[]),B2=apply(sieve,primesUsed),pairs=vector(256,j,[(j-1)\8,(j-1)%8]),counts=List());
 for(i=1,#primesUsed,
   pairs=select(s->#setintersect(A[i][s[1]+1],B2[i][s[2]+1]),pairs);
   listput(counts,#pairs));
 print("After successive primes ",primesUsed,": ",Vec(counts));
 if(t==1/2,
   check(#pairs && prod(j=1,#pairs,setsearch(L2,pairs[j][2])!=0),"linear dyadic restriction");
   print("Every surviving second half is locally divisible by two at the linear place.");
   pairs=select(s->setsearch(L1,s[1]),pairs));
 print("Final class pairs: ",#pairs);
 check(#pairs==if(t==1/2,4,if(extended,24,48)),"number of pairs");
 if(extended,
   my(boxes=Set(apply(s->vector(#primesUsed,i,setintersect(A[i][s[1]+1],B2[i][s[2]+1])),pairs)));
   check(#boxes==if(t==1/2,1,6),"number of residue products");
   for(j=1,#boxes,
     print1("BOX ",if(t==1/2,1,2));
     for(i=1,#primesUsed,my(v=boxes[j][i],p=primesUsed[i]);
       check(!setsearch(v,p) && !setsearch(v,1),"finite reciprocal coordinates");
       print1(" ",p," ",#v);for(k=1,#v,print1(" ",v[k])));
     print());
   return());
 for(i=1,#primesUsed,my(R=Set(concat(apply(s->setintersect(A[i][s[1]+1],B2[i][s[2]+1]),pairs))));
   check(setsearch(R,lift(Mod(t,primesUsed[i])))!=0,"known point");
   print("mod ",primesUsed[i]," residues ",R))
};
if(getenv("MSS_HEIGHT")=="yes",primesUsed=concat(primesUsed,[607,1117,1231,1669,1913,2423]);run(1/2,1);run(-2,1);print("SIEVE COMPLETE"),run(1/2);run(-2));
