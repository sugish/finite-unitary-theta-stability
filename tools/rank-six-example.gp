\\ Each input line holds the values of one Weil column on all 324 source classes.
read_columns(path) = Mat(apply(line -> Col(eval(line)), readstr(path)));

\\ For a full-rank square submatrix A of the relative target matrix,
\\ denominator(A^-1) kills the quotient by the columns of A, hence also
\\ the quotient by all target columns. Permuting columns chooses a second
\\ submatrix. The gcd of the two annihilators is an annihilator.
minor_annihilator(cols, stride) = {
  my(rows = matsize(cols)[1], count = #cols, allrows = (1 << rows) - 1);
  if(gcd(stride, count) != 1, error("stride does not permute columns"));
  my(indices = vector(min(8*rows, count), k, 1 + k*stride % count));
  my(permuted = vecextract(cols, allrows, indices));
  my(pivots = matindexrank(Mod(permuted, 127))[2]);
  if(#pivots != rows, error("rank-deficient minor modulo 127"));
  return(denominator(vecextract(permuted, allrows, pivots)^-1));
};

rank_six_example() = {
  my(stable = read_columns("stable.txt"), target = read_columns("target.txt"));
  \\ The stable lattice contains each centralizer times its class indicator
  \\ (proof.md). The group order therefore kills its ambient quotient.
  my(order = 2^15 * prod(j = 1, 6, 2^j - (-1)^j));
  my(basis = mathnfmodid(stable, order), inv = basis^-1, den = denominator(inv));
  my(coords = ((den*inv)*target)/den);
  if(denominator(coords) != 1, error("target columns outside stable lattice"));
  my(bound = gcd(minor_annihilator(coords,73), minor_annihilator(coords,401)));
  \\ Start with bound times the identity, then add every target column.
  \\ The certified annihilator ensures that the initial columns already lie
  \\ in the full target lattice. Batching limits working memory.
  my(h = bound * matid(matsize(basis)[1]));
  forstep(j = 1, #coords, 128,
    h = mathnfmodid(matconcat([h, coords[,j..min(j+127,#coords)]]), bound));
  my(factors = vecsort(select(x -> x != 1, matsnf(h))));
  print("nonunit Smith factors = ", factors);
};

iferr(rank_six_example(), e, print(e); quit(1));
quit;
