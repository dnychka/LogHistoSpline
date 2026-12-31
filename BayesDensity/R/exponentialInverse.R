# integral over [a1,u] for  exp( g(x))
# g(x) is linear over [a1, a2] with g(a1)=g1, g(a2)= a2 
# find w so that int[a1, w] exp(g(x)) dx   =v
#
exponentialInverse <- function(a1,a2,g1,g2,v)
  {
# 
  if( any( (a1>a2)) ){
    stop( " some a1 greater than a2")
  } 
  
  # exact integrals assuming linear interpolation between midpoints on log scale
  # can handle unequalwidths
  deltaA<- a2-a1
  deltaG<- g2-g1
  testV<- (deltaA/deltaG)*exp(g1)*(exp(deltaG)-1)
  if(any(v > testV)){
    stop( "v outside range of interval ")
  }
  #
  rho = log(v*deltaG/(deltaA*exp(g1)) +1)/deltaG
  w<- rho*deltaA + a1
  return(w)
}