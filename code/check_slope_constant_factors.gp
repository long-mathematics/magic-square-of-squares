\\ Compare each generic character quotient at two smooth fibers over F_31.
\\ Run gp -fq code/check_slope_constant_factors.gp.
testPrime = 31;
secondSlopes = [4, 5, 6, 7, 11];
grid = vector(9, j, [(j-1)\3 - 1, (j-1)%3 - 1]);
cyclotomicOrders = select(n -> eulerphi(n) <= 36, [1..2592]);
cyclotomics = vector(#cyclotomicOrders, j, polcyclo(cyclotomicOrders[j], y));

branchValues(labels, s) = vector(#labels, j, (labels[j][1]*s + labels[j][2]) % testPrime);

frobenius(labels, s) = {
  my(roots = branchValues(labels, s));
  if (#Set(roots) != #roots, error("branch collision", [s, labels]));
  hyperellcharpoly(Mod(1, testPrime) * prod(j=1, #roots, x - roots[j]))
};

noCommonFactor(P, Q) = {
  my(d = poldegree(Q));
  my(homogeneous = sum(j=0, d, polcoef(Q, j) * x^j * y^(d-j)));
  my(ratios = polresultant(P, homogeneous, x));
  if (poldegree(ratios) != poldegree(P)*d, error("unexpected resultant degree"));
  for (j=1, #cyclotomics,
    if (poldegree(cyclotomics[j]) <= poldegree(ratios) && ratios % cyclotomics[j] == 0,
      return(0)
    )
  );
  1
};

checkAll() = {
  my(counts = vector(#secondSlopes), degrees = vector(3));
  foreach(concat([3], secondSlopes), s,
    if (#Set(branchValues(grid, s)) != 9, error("singular full slope", s))
  );
  for (mask=1, 511,
    my(indices = select(j -> bittest(mask, j-1), [1..9]), d = #indices);
    if (!setsearch([4, 6, 8], d), next);
    my(labels = vector(d, j, grid[indices[j]]), base = frobenius(labels, 3), witness = 0);
    for (j=1, #secondSlopes,
      if (noCommonFactor(base, frobenius(labels, secondSlopes[j])), witness = j; break)
    );
    if (!witness, error("no certificate", labels));
    counts[witness]++;
    degrees[d/2-1]++
  );
  if (degrees != [126, 84, 9] || counts != [154, 56, 6, 2, 1], error("counts", [degrees, counts]));
  print("Certified character factors by degree: ", degrees);
  print("Certified by second slope ", secondSlopes, ": ", counts)
};
iferr(checkAll(), e, print(e); quit(1));
quit(0);
