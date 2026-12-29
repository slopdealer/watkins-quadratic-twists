\\ Exact Hecke eigenspaces, integral polarizations and Manin constants at the base levels.
default(parisizemax,300000000)
default(parisize,48000000)
V=[[[1,0,0,0,1],433,28],[[0,0,0,-4,1],916,132],[[0,1,0,3,4],1324,108],[[0,1,0,-10,9],1028,132]];
{
for(i=1,#V,
  my(z=V[i],E=ellinit(z[1]),n=ellglobalred(E)[1],M=msinit(n,2));
  my(L=msfromhecke(M,apply(p->[p,ellap(E,p)],[2,3,5,7])));
  if(n!=z[2] || matsize(L)[2]!=2,error("eigenspace"));
  my(B=mspetersson(M,mslattice(M,L)),c=ellmaninconstant(E,0));
  if(abs(B[1,2])!=z[3] || c!=1 || #ellisomat(E,0,1)[1]!=1,error("base"));
  print([n,matsize(L),B,c])
)
}
\\ Independent numerical checks of the normalized degrees. Only the small bases above use msinit.
{
for(i=1,3,
  my(z=V[i],E=ellinit(z[1]),D=[-131,-81695,-79][i]);
  my(F=ellminimalmodel(elltwist(E,D)), m=z[3]);
  forprime(q=3,abs(D),if(D%q==0,m*=(q-1)*((q+1)^2-ellap(E,q)^2)));
  if(ellglobalred(F)[1]!=z[2]*D^2,error("conductor"));
  print([D,F[1..5],ellglobalred(F)[1],m,valuation(m,2)]);
  if(i!=2 && ellmoddegree(F)!=m,error("normalized degree check"))
)
}
\\ The exceptional square at 163 and the smallest rank-three equality.
{
for(i=1,2,
  my(E=ellinit([[0,-1,0,-54,169],[0,1,0,-9,16]][i]));
  print([ellglobalred(E)[1],E.disc,ellrank(E),ellmoddegree(E)])
)
}
\\ Two even twists outside Allen's direct hypothesis.
{
for(i=1,2,
  my(E=ellinit([[1,-1,0,1,-1],[1,0,1,1,0]][i]),D=[-4,-8][i]);
  if(!polisirreducible(Mod(1,[13,5][i])*(4*x^3+E.b2*x^2+2*E.b4*x+E.b6)),error("2-torsion"));
  my(F=ellminimalmodel(elltwist(E,D)));
  print([E.disc,ellglobalred(E)[1],D,F[1..5],ellglobalred(F)[1],ellrank(F),ellmoddegree(E),ellmoddegree(F)])
)
}
quit
