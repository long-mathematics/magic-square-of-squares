\\ Finite arithmetic in notes/rank-three-local.md. Run gp -fq code/check_rank_local.gp.
check(ok,msg)=if(!ok,error(msg));
hits=List();
{
for(w=1,68,forstep(s=-1,1,2,
  my(n=2^w+s,A=factor(n));
  check(factorback(A)==n,"factorization");
  for(i=1,matsize(A)[1],
    my(p=A[i,1]);
    check(isprime(p),"prime certificate");
    if(A[i,2]>=2 && p%8==1,listput(hits,[w,s,p])))))
}
check(Vec(hits)==[[68,1,17]],"first possible exponent");
print("Edge test through 68: ",Vec(hits));
\\ Choose Gaussian primes with odd real part. The sign of the imaginary part is arbitrary.
gpprime(p)={forstep(u=1,sqrtint(p),2,my(v);if(issquare(p-u^2,&v),return(u+I*v)));error("split prime expected")};
raw(p,pi,k,n)=p^(2*(k-abs(n)))*if(n<0,conj(pi),pi)^(4*abs(n));
count=0;
{
forprime(p=5,100,if(p%4==1,
  my(pi=gpprime(p),ii=Mod(real(pi),p)/imag(pi));
  check(ii^2==-1,"Gaussian embedding");
  forprime(q=5,65,if(q%4==1 && q!=p,
    my(rho=gpprime(q));
    for(k=1,4,for(n=-k,k,if(n,
      for(j=-2,2,
        my(Z=raw(p,pi,k,n)*raw(q,rho,2,j),l=k-abs(n),D=imag(Z));
        check(valuation(D,p)==2*l,"offset valuation");
        check(real(Z)%4==1 && imag(Z)%8==0,"phase normalization");
        check((2*ii*sign(n)*(D/p^(2*l)))^((p-1)/4)==kronecker(q^(2-abs(j)),p),"quartic formula");
        count++))))))))
}
print("Signed quartic checks: ",count);
\\ At Q the two outside residual Laurent monomials multiply to 1.
forstep(s=-1,1,2,check((x^(-2)*y)*(x^2/y)/(x^s)^2==x^(-2*s),"Q elimination"));
check((x^(-2)*y*z)/(x^(-2)*y^(-1)*z)==y^2,"R ratio");
check(select(q->factor(q)[1,1]%4==1 && isprimepower(q),[2..sqrtint(107)])==[5],"Q bound");
check(select(p->5^4<=2*p^2 && p^4<27*5^6,[1..50])==[18..25],"P interval");
check(!sum(p=18,25,prod(i=1,matsize(factor(p))[1],factor(p)[i,1]%8==1)),"P support");
print("Both signs and final prime-power bounds passed.");
quit;
