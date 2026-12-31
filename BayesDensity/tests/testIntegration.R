
delta<- .1
binMidpoints<- seq( delta/50, 6,delta)
N<- length( binMidpoints)
gHat<- log(dgamma( binMidpoints, shape=2))

ind<- 10
 a1<-binMidpoints[ind]
 a2<- binMidpoints[ind +1]
 g1<- gHat[ind]
 g2<- gHat[ind+1]
# 
look0<- integrateExponentialInterval(a1,a2, g1,g2, (a1+a2)/2)
m<- 5e4
xTmp<- seq( a1,(a1+a2)/2,length.out=m)
fTmp<-exp((xTmp- a1)*g2/(a2-a1) +(a2-xTmp)*g1/(a2-a1))
delta<- (xTmp[2]- xTmp[1])
look0Test<- sum( .5*( fTmp[-1] + fTmp[-m] )*delta )
test.for.zero( look0, look0Test)


indX<- 20
a1<-binMidpoints[indX]
a2<- binMidpoints[indX+1]
g1<- gHat[indX]
g2<- gHat[indX+1]
# 

look0<- integrateExponentialInterval(a1,a2, g1,g2)
obj$cdf$y[indX+1]  - obj$cdf$y[indX]

aTest<- (a1+ a2)/2
look1<- integrateExponentialInterval(a1,a2, g1,g2,aTest)
look1Test<-exponentialInverse(a1,a2, g1,g2,look1)
test.for.zero( aTest, look1Test)


obj<- setupDensityEvaluation( gHat,binMidpoints)
exact<-  pgamma(binMidpoints,shape=2)
relError0<- abs(obj$cdf$y - exact)/((exact)*(1-exact))
stats( relError0[-c(1,2)])
 
look1<- pBayesDensity(obj,binMidpoints)
test.for.zero( look1, obj$cd$y)

relError1<- abs(look1 - exact)/((exact)*(1-exact))
stats( relError1)

xGrid<- seq( binMidpoints[1], 18, length.out=5e4)
exactBig<-  dgamma(xGrid,shape=2)
look2<- dBayesDensity( obj, xGrid )
delta<- xGrid[2]-xGrid[1]
sum( (look2[-1]+look2[-N] )*.5*delta)


relError1<- abs(look2 - exactBig)/(exactBig+1e-5)
stats( relError1)

exactBig<-  pgamma(xGrid,shape=2)
look3<- pBayesDensity( obj, xGrid)
stats( abs(look3 - exactBig)/(exactBig*(1-exactBig)))

pGrid<- seq( .1, .9, length.out=50)
exact<-  qgamma(pGrid,shape=2)
look4<-  qBayesDensity( obj, pGrid)
test.for.zero( exact, look4)
