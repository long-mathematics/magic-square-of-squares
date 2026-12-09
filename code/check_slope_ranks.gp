\\ Check equal-sum pairs of offsets at all reduced slopes through height 100.
\\ Run from the repository root with gp -fq -s 128M code/check_slope_ranks.gp.
rankCache = Map();

rankUpperBound(d, f) = {
  my(common = gcd(d,f), key, upper);
  d /= common;
  f /= common;
  key = [d,f];
  if (!mapisdefined(rankCache,key,&upper),
    my(curve = ellinit([0,-(d^2+f^2),0,d^2*f^2,0]));
    upper = ellrank(curve)[2];
    mapput(rankCache,key,upper)
  );
  upper
};

rankZeroWitness(u, v) = {
  my(c = Set([0,u,-u,v,-v,v+u,-v-u,v-u,u-v]));
  if (#c != 9, error("repeated offset"));
  for (i=1,6, for (j=i+1,7, for (k=j+1,8, for (l=k+1,9,
    if (c[i]+c[l] == c[j]+c[k],
      if (rankUpperBound(c[k]-c[j],c[l]-c[i]) == 0,
        return([c[i],c[j],c[k],c[l]])
      )
    )
  ))));
  []
};

checkSlopes() = {
  my(total = 0, remaining = List(), expected);
  for (v=2,100, for (u=1,v-1,
    if (gcd(u,v)==1 && v!=2*u,
      total++;
      if (!#rankZeroWitness(u,v), listput(remaining,[u,v]))
    )
  ));
  expected = [[26,51],[19,60],[41,60],[38,63],[29,65],[60,71],
              [60,79],[53,85],[3,86],[29,94],[33,97],[80,97]];
  if (total!=3042 || Vec(remaining)!=expected, error("unexpected slope results"));
  print(total-#remaining," of ",total," slopes excluded by rank-zero elliptic quotients");
  print("Remaining ", Vec(remaining));
};

iferr(checkSlopes(), e, print(e); quit(1));
quit(0);
