\\ Two exceptional first factors from partial_square_gcd.py and check_square_gcd.
\\ GP 2.17.3. The rank argument is independent of the local partner sieve.
checkphase(x,y,which) = {
    my(m=x^2+y^2, a=4*x*y*(x^2-y^2), b=(x^2-y^2)^2-4*x^2*y^2);
    my(c=m^2, u, v, E, proof);
    if (a^2+b^2 != c^2, error("phase"));
    if (which==1, u=c^2; v=b^2, u=b^2; v=-a^2);
    E=ellinit([0,-(u+v),0,u*v,0]);
    proof=ellrank(E);
    print([x,y],"  roots ",[0,u,v],"  ellrank ",proof);
    if (proof[2] != 0, error("no rank-zero bound"));
}
checkphase(5,-12,2);
checkphase(1517,156,1);
quit;
