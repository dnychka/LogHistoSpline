# integral over [a1,u] for  exp( g(x))
# g(x) is linear over [a1, a2] with g(a1)=g1, g(a2)= a2 
integrateExponentialInterval<- function(a1,a2,g1,g2,u=NULL)
  {
# 
  if( any( (u<a1) | (u> a2)) ){
    stop( "u outside interval for the integral ")
  }
  if( any( (a1>a2)) ){
    stop( " some a1 greater than a2")
  }
# 
  if( is.null(u[1])){
    u<- a2
  }
  # exact integrals assuming linear interpolation between midpoints on log scale
  # can handle unequalwidths
  deltaA<- a2-a1
  deltaG<- g2-g1
  #
  w<- (u - a1)/deltaA
  integralIntervals<- (deltaA/deltaG)*exp(g1 )*(exp(w*deltaG)-1)
  return(integralIntervals)
}