\\ Specializations of the two infinity points on all 126 monic quartics.
\\ Run with gp -fq code/check_slope_torsion.gp.
torsionPolynomials(labels) = {
  my(a=labels[2]-labels[1], b=labels[3]-labels[1], c=labels[4]-labels[1]);
  my(L=a*b*c, m=(a+b+c)/2, a2=a*b+a*c+b*c, a4=2*m*L);
  my(X=m^2-a2, Y=-L-m*X, D=3*X^2+2*a2*X+a4);
  my(f3=D^2-4*Y^2*(a2+3*X), f4=D*f3+8*Y^4);
  [Y,f3,f4]
};

isParallelogram(labels) = {
  my(a=labels[1],b=labels[2],c=labels[3],d=labels[4]);
  a+b==c+d || a+c==b+d || a+d==b+c
};

specializations(labels) = {
  my(polys=torsionPolynomials(labels), generic=isParallelogram(labels), hits=List());
  if ((prod(i=1,3,polys[i])==0)!=generic, error("generic torsion mismatch"));
  if (generic, return([]));
  for (i=1,3, foreach(nfroots(,polys[i]), s,
    if (s>1 && s!=2,
      my(symmetry=isParallelogram(subst(labels,x,s)), key=[s,i]);
      if (symmetry!=(i==1), error("unexpected symmetry at specialization"));
      listput(hits,key)
    )
  ));
  Vec(hits)
};

checkInfinitySections() = {
  my(labels=vector(9,k,((k-1)%3-1)+((k-1)\3-1)*x), counts=Map(), generic=0);
  for (i=1,6, for (j=i+1,7, for (k=j+1,8, for (l=k+1,9,
    my(quartet=[labels[i],labels[j],labels[k],labels[l]]);
    generic+=isParallelogram(quartet);
    foreach(specializations(quartet),key,
      my(count=0); mapisdefined(counts,key,&count); mapput(counts,key,count+1)
    )
  ))));
  my(expected=[[3,1,12],[4,1,2],[3/2,1,6],
               [4,2,4],[5,2,2],[7,2,2],[8,2,6],[16,2,2],
               [5/4,2,4],[8/5,2,2],[8/7,2,4],[16/7,2,2]]);
  if (generic!=22 || #counts!=#expected,error("incorrect number of cases"));
  for (i=1,#expected,
    my(row=expected[i]);
    if (mapget(counts,[row[1],row[2]])!=row[3],error("incorrect count"));
    print("s=",row[1],"  test=",row[2],"  quartets=",row[3])
  );
  print("22 parallelograms and 104 other quartets checked.")
};
iferr(checkInfinitySections(), e, print(e); quit(1));
quit(0);
