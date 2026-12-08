\\ Deterministic 2-isogeny bounds for the two mixed degree-nine covers.
\\ Run gp -fq -s 128M code/genus_two_mixed.gp from the repository root.
check(ok,msg)=if(!ok,error(msg));
cp=polcompositum(y^3-y+1,y^3-y^2+y-2,1)[1];
K=bnfinit(cp[1],1); a=cp[2]; u=cp[3]; b=(1-u-u^2)/2;
check(poldegree(K.pol)==9 && K.no==1 && K.sign==[1,4] && bnfcertify(K),"certified field");
check(a^3-a+1==0 && 2*b^3-3*b^2-2*b+4==0,"field embeddings");
U=x^2+a*x+a^2-1; V=2*x^2+(2*b-3)*x+2*b^2-3*b-2;
check((x-a)*U==x^3-x+1 && (x-b)*V==2*x^3-3*x^2-2*x+4,"quadratics");
basis=vector(9,i,a^((i-1)%3)*u^((i-1)\3));
elt(v)=sum(i=1,#v,v[i]*basis[i]);
sc=[elt([-2,-2,2,3,-2,-3,0,0,2]),elt([-4,1,8,0,-5,-4,4,-1,0])/8];
\\ For each cover and dyadic place list witnesses for E, then its dual.
W13=[[[-8,-8,-8]],[[16,80,-64],[-48,-32,32]]];
W16=[[[0,-8,10,16,16,-14]],[[-72,-40,8,120,8,-24],[4,-8,-8,0,-4,4],[8,4,-8,-4,8,-4],[0,12,8,12,-4,0],[12,4,-16,-8,4,-8],[-4,-4,4,-12,8,4]]];
W23=[[[-96,-64,32]],[[0,-64,0],[64,-128,-64]]];
W26=[[[-3,0,1,4,-2,-1],[0,0,-4,3,3,0]],[[-16,32,32,32,-16,-16],[-8,8,8,-12,0,16],[8,-16,-12,16,4,-8],[16,8,-4,-24,0,8],[4,0,-4,4,0,8]]];
wits=[[W13,W16],[W23,W26]];
gen(P)=nfbasistoalg(K,bnfisprincipal(K,P,3)[2]);
gens(w)=concat(concat([Mod(-1,K.pol)],K.fu),apply(gen,Vec(idealfactor(K,w)[,1])));
loc(P)=[P,gen(P),idealstar(K,idealpow(K,P,if(P.p==2,3,1)),2,2)];
bits(w,l)={my(v=nfeltval(K,w,l[1]),g=w/l[2]^v);Mod(concat([v%2],Vec(ideallog(K,g,l[3]))%2)~,2)};
cols(VV,l)=Mat(apply(w->bits(w,l),VV));
localimage(l,A,F,W,n)={
  my(X=apply(elt,W),M);
  for(i=1,#X,check(X[i]!=0 && nfislocalpower(K,l[1],X[i]*(X[i]^2+A*X[i]+F),2),"dyadic point"));
  M=cols(concat([F],X),l);
  check(matrank(M)==n,"dyadic rank");
  matker(M~)~
};
dyadic=vecsort(idealprimedec(K,2),P->P.f);
check(apply(P->[P.e,P.f],dyadic)==[[1,3],[1,6]],"dyadic places");
run(j)={
  my(t=[-2,1/2][j],d=subst(U*V,x,t)/sc[j]^2,J0=poldisc(U),J2=poldisc(V));
  my(B=d*(poldisc(U-V)-J0-J2),C=d^2*J0*J2,D=B^2-4*C,S=gens(C),R=gens(D));
  my(M=matrix(0,#S),N=Mod(Mat(apply(w->(1-nfeltsign(K,w)[1])/2,R)),2));
  my(Ls=Vec(idealfactor(K,C*D)[,1]),P,l,vs,count=[0,0,0],n,A0,A1,M0,N0);
  check(denominator(apply(w->nfalgtobasis(K,w),[B,C,D]))==1,"integrality");
  check(apply(w->nfeltsign(K,w)[1],[B,C,D])==[1,1,1],"real signs");
  check([#S,#R]==[[14,11],[13,11]][j],"ambient dimensions");
  for(i=1,#Ls,
    P=Ls[i]; if(P.p==2,next);
    l=loc(P);vs=apply(w->nfeltval(K,w,P),[B,C,D]);
    if(P.p==5,
      check(P.f==2 && nfislocalpower(K,P,C,2),"5-adic torsion");
      if(vs==[0,0,2],
        check(nfislocalpower(K,P,-B/2,2),"5-adic root");count[1]++,
        check(vs==[1,2,2] && !nfislocalpower(K,P,D,2),"5-adic nonsquare");count[2]++);
      M=matconcat([M;cols(S,l)]),
      check((P.p==23 || P.p==83) && vs==[0,1,0],"odd support");
      count[3]++;N=matconcat([N;cols(R,l)])
    )
  );
  check(count==[2,2,5],"odd place counts");
  for(i=1,2,
    P=dyadic[i];l=loc(P);n=if(i==1,2,j);
    A0=localimage(l,B,C,wits[j][i][1],n);
    A1=localimage(l,-2*B,D,wits[j][i][2],2+P.f-n);
    M=matconcat([M;A0*cols(S,l)]);N=matconcat([N;A1*cols(R,l)])
  );
  M0=#S-matrank(M);N0=#R-matrank(N);
  check([M0,N0]==[2+j,5],"isogeny dimensions");
  print("t0 = ",t,", ambient dimensions ",[#S,#R],", constraint ranks ",[matrank(M),matrank(N)],", rank at most ",M0+N0-2)
};
run(1);
run(2);
