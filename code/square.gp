default(parisizemax,384000000)
default(parisize,64000000)
default(realprecision,19)
{
for(i=1,#V,
  my(p=V[i][1],k=V[i][2],A=V[i][3],E=ellinit(A),G=ellglobalred(E));
  if(G[1]!=p^2 || G[2][1]!=1 || abs(E.disc)!=p^k,error("bad model"));
  my(R=ellrank(E),m=0);
  if(R[2]>=2, m=ellmoddegree(E));
  print([p,k,A,R[1..3],m]);
)
}
quit
