dBayesDensity <- function(obj, x = NULL, logDensity=FALSE) {
  # copy linear coefficients for log density tail 
  # right tail:  aTail[1]*( x- xr[1]) + bTail[1]
  #  left tail:  aTail[2]*( x- xr[2]) + bTail[2]
  # this functions assumes object that has
  # been normalized to integrate to one as a 
  # piecewise linear function at obj$logPdf$x
  # Note: extrapolation is linear so this
  # works for exponential tails
    logY<- splintLinear(obj$logPdf$x,
                        obj$logPdf$y,
                        x)
    if( !logDensity){
    y <- exp(logY)
    }
    else{
      y<- logY
    }
    xr<- obj$xr
    if( obj$threshold[1]){
      y[ x< xr[1]]<-0
    }
    if( obj$threshold[2]){
      y[ x > xr[2] ]<-0
    }
  return(y)
}
