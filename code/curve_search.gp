\\ Bounded search in the displayed affine coordinates, not a completeness proof.
f=(8*x^3-12*x^2+4*x-1)*(16*x^3-12*x^2-4*x-1);
g=x^8-16*x^6+126*x^4+80*x^2+1;
h=x*(x^4-16*x^3+126*x^2+80*x+1);
search(poly,expected)={
  my(points=hyperellratpoints(poly,10^6));
  if(Set(points)!=Set(expected),error("Unexpected list: ", points));
  print(#points," affine points: ",points);
};
pos=[[-2,143],[-1,25],[0,1],[1,1],[1/2,2],[3/2,10],[1/4,5/4]];
search(f,concat(pos,apply(P->[P[1],-P[2]],pos)));
search(g,[[0,1],[0,-1]]);
search(h,[[0,0]]);
