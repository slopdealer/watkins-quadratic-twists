\\ V comes from sample.py. The rank and two-cover routines use PARI's 2-descent.
default(parisizemax,256000000)
default(parisize,32000000)
setrand(1)
{
for(i=1,#V,
  my(z=V[i], E=ellinit(z[2]), G=ellglobalred(E), p=G[4][2,1], a=valuation(E.disc,2), b=valuation(E.disc,p));
  my(R=ellrank(E), S=#ell2cover(E), A=0, c=elllocalred(E,2)[4]);
  if(E.disc!=z[5] || G[2][1]!=1,error("bad input"));
  if(E.disc>0,
    for(j=1,#R[4],
      my(u=R[4][j][1], g=4*x^3+E.b2*x^2+2*E.b4*x+E.b6);
      if(polsturm(g,[u,+oo])==2,A=1;break)
    )
  );
  my(coords=apply(P->[numerator(P[1]),denominator(P[1]),numerator(P[2]),denominator(P[2])],R[4]));
  print("[",Strchr(34),z[1],Strchr(34),",", [G[1],p,a,b,c,elllocalred(E,p)[4],E.disc>0,A,z[3],R[1],R[2],S,valuation(z[4],2)],",",coords,"]")
)
}
quit
