#
setupBayesDensityObject<- function(fitObject)
                                  {
  binMidpoints<- fitObject$z_grid
  logLambdaHat<- fitObject$post_log_density_z
  threshold<- fitObject$threshold
  N<- length( binMidpoints)
# terminology is confusing the N midpoints of histogram 
# are used to define the density and the probabilities
# are found for the N-1 intervals found using the  midpoints 
# the endpoints. 
  
  xr<- range( binMidpoints)
  
  # linear extrapolation beyond range of binMidpoints
  yEnd<- c(logLambdaHat[1], logLambdaHat[N])
  yD<- c( (logLambdaHat[2] -logLambdaHat[1]  )/(binMidpoints[2]-  binMidpoints[1]),
          (logLambdaHat[N] -logLambdaHat[N-1])/(binMidpoints[N]-  binMidpoints[N-1])
          )
  # e.g. 
  # extrapolation at right end points is  exp( xb +a )
  # b = (logLambdaHat[N]- logLambdaHat)/ (binMidpoint[N]- binMidpoint[N-1])
  # a= logLambdaHat[N]- binMidpoint[N]*b 
  # integral from binMidpoint[N] to infinity of exp( xb +a )
  # is -(1/b)* exp(binMidpoint[N]*b + a ) = -1/b exp(logLambdaHat[N])
  
  #
  # integrals of intensity extending below first midpoint and past the
  #
  I1<-I3<- 0
  
  if( !threshold[1]){
# integral before xr[1] assuming exponential tails. 
  if( yD[1]< 0){
    warning("left derivative at end point is negative")
  }
    I1<- exp( yEnd[1])/ yD[1]
  }
  if( !threshold[2]){
  # integral beyond xr[2] assuming exponential tails. 
  I3<-  -exp( yEnd[2])/ yD[2]
  if( yD[2] > 0){
    warning("right derivative at end point is positive")
  }
  }
#
# integrate the spline/GP part
# interval is xr[1], xr[2]
# I2 is its  integral assuming peicewise linear log density between 
# midpoints. 
#
intIntervals<- integrateExponentialInterval(
                             binMidpoints[-N],
                             binMidpoints[-1],
                             logLambdaHat[-N],
                             logLambdaHat[-1],
                             u=NULL
                             )

#  intervals with range of logLambdaHat normailzed to sum to 1.
I2<-  sum( intIntervals)
# add integrals of all three parts to get normalization
  nConstant<-   I1 + I2 + I3
  probLeft<-    I1 / nConstant
  probMiddle<-  I2 / nConstant 
  probRight<-   I3 / nConstant
  #CDF at right midpoint
  cdfRight<- probLeft + cumsum(intIntervals)/nConstant
  # probLeft is cdf at first midpoint.
  cdf<-  c(probLeft, cdfRight )
  # log density now normalized.
  gHat<- logLambdaHat - log(nConstant)
  
# get linear coefficients for log density tail 
# right tail:  aTail[1]*( x- xr[1]) + bTail[1]
#  left tail:  aTail[2]*( x- xr[2]) + bTail[2]
  bTail<- yEnd - log(nConstant)
  aTail<- yD
# values at  bin midpoints should be stable because xGrid is much larger 
# than number of bins
  obj<-list(  
             logPdf = list( x = binMidpoints, y = gHat     ),
                pdf = list( x = binMidpoints, y = exp(gHat)), 
                cdf = list( x = binMidpoints, y = cdf),
                gHat= gHat, # this is now normalized!
           probLeft = probLeft,
          probRight = probRight,
         probMiddle = probMiddle,
                  I = c(I1,I2,I3),
              aTail = aTail,
              bTail = bTail, 
          threshold = threshold,
         I2=I2,
         binMidpoints= binMidpoints,
         xr = xr,
         nConstant= nConstant
          )
  class(obj)<-"BayesDensity"
  return(obj)
}

