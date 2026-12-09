\\ Rational certificate of L(E,1)>0 from exact modular coefficients.
\\ gp -fq -s 160M code/check_slope_central.gp . All comparisons are between integers
\\ or rationals. The root number and the conductor come from the integral curve.
atanPartial(z,n)=sum(k=0,n-1,(-1)^k*z^(2*k+1)/(2*k+1));

verifyCentral()={
  my(E=ellinit([0,-803912,0,71258759680,0]), N=ellglobalred(E)[1]);
  if (N!=2111040755520 || ellrootno(E)!=1,error("conductor or sign"));
  my(piLow=16*atanPartial(1/5,8)-4*atanPartial(1/239,9));
  my(piHigh=16*atanPartial(1/5,9)-4*atanPartial(1/239,8));
  my(H=2^40, D=sqrtint(N*H^2), xLow=2*piLow*H/(D+1), xHigh=2*piHigh*H/D);
  if (!(0<xLow && xLow<xHigh && xHigh<1),error("exponential bounds"));
  my(Q=2^56,lo=floor(Q*(1-xHigh+xHigh^2/2-xHigh^3/6)),hi=ceil(Q*(1-xLow+xLow^2/2)));
  if (!(0<lo && lo<hi && hi<Q),error("dyadic bounds"));
  my(M=4000000, a=ellan(E,M), V=0);
  forstep(n=M,1,-1,V=(lo*(V+((Q*a[n])\n)))\Q);
  \\ Errors cover two integer truncations per step and the difference
  \\ between exp(-2*pi/sqrt(N)) and the lower dyadic endpoint.
  my(roundErr=2*M/Q, paramErr=2*((hi-lo)/Q)/(1-hi/Q)^2);
  if (!(M*(1-hi/Q)>16 && (8/3)^16>2^22),error("tail exponential"));
  my(tailErr=2/(2^22*(1-hi/Q)));
  my(lower=2*(V/Q-roundErr-paramErr-tailErr));
  if (lower<=1967/125,error("central lower bound"));
  print("Coefficient count ", M, "; q dyadic numerators ",[lo,hi]," over ",Q);
  print("Truncated Horner numerator ",V,". Certified L(E,1)>",floor(lower*1000)/1000);
};
iferr(verifyCentral(),err,print(err);quit(1));
quit(0)
