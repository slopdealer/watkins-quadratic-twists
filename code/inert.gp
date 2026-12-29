default(parisizemax,100000000)
default(parisize,32000000)
setrand(1)
{
for(i=1,#V,
  my(z=V[i],E=ellinit(z[3]),hit=-1);
  if(E.disc>0,
    hit=0;
    my(P=ellrank(E)[4]);
    for(j=1,#P,
      my(u=P[j][1],g=4*x^3+E.b2*x^2+2*E.b4*x+E.b6);
      if(polsturm(g,[u,+oo])==2,hit=1;break)
    )
  );
  forprime(q=3,10000,
    if(q%4==3 && q*q*z[1]>500000 && z[1]%q && ellap(E,q)%2,
      my(F=ellminimalmodel(elltwist(E,-q)),R=ellrank(F));
      print([q,ellap(E,q),ellglobalred(F)[1],R[1],R[2],hit]); break
    )
  )
)
}
quit
