\\ Michael Rubinstein, rank 4 records, first ten by conductor
\\ https://www.math.uwaterloo.ca/~mrubinst/elliptic_curves/records/rank_4.html
default(parisizemax,880000000)
default(parisize,64000000)
default(realprecision,16)
V=[[1,-1,0,-79,289],[0,1,1,-72,210],[1,0,1,-35,90],[1,0,0,-202,1089],[1,-1,0,-34,64],[0,1,1,-534,4578],[0,1,1,-22,50],[1,-1,1,-762,8505],[1,0,1,-103,462],[0,1,1,-32,72]];
{
for(i=1,#V,
  my(E=ellinit(V[i]), n=ellglobalred(E)[1], m=0);
  if(n<500000 || isprime(n), next);
  if(type(only)=="t_INT" && only!=n,next);
  my(R=ellrank(E));
  m=ellmoddegree(E);
  print([V[i],n,R[1],R[2],m,valuation(m,2)])
)
}
quit
