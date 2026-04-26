#'@title polynomial regression test based on TEP's
#'
#' @description Performs tests of the null hypothesis that the data Y
#' are observations at equally spaced points of a polynomial of degree p-1, 
#' focused to detect the addition of a term with degree p
#'
#' @details The tests statistics are quadratic forms in introduced by the authors in
#' \emph{Goodness-of-fit tests for continuous regression},Methodology and Computing in 
#' Applied Probability, Kluwer Academic Publishers, vol.11, 119-144, 2009,
#' @param Y Vector containing the data
#' @param p Integer specifying the polynomial degree
#' @param m Integer, Number of Legendre polynomials evaluated at the sample points -1
#' @param n_sim Integer, Number of Monte Carlo evaluations to estimate the p-value
#' (defaults to 1000)
#'
#' @return A list with
#'   \itemize{
#'     \item `"pval"` — The p-value of the sample estimated by MC
#'     \item `"Q"` — The value of the test statistic 
#'   }
#'
#' @examples
#' \dontrun{
#' x=1:20/21
#' p=4
#' pol=poly(x,degree=p-1)
#' Y=pol%*%c(1,2,-1)+.05*rnorm(length(x))
#' TEPreg(Y,3,10)
#' $Q
#'       [,1]
#' [1,] 1.890678
#' $pval
#' [1] 0
#' TEPreg(Y,4,10)
#' $Q
#'         [,1]
#' [1,] 0.00687769
#' $pval
#' [1] 0.48175
#' [1] 0.4881
#' }
#'
#' @export
TEPreg=function(Y,p,m,n_sim=1000){
	ep <- eps(Y,p,m)
	sig2 <- sigma2(Y)
	Cmat <- C(m)
	Q <- t(ep)%*%Cmat%*%ep/sig2
	Qsim <- sapply(1:n_sim,function(i){
		Ysim <- sqrt(sig2)*rnorm(length(Y))}
		)
	pval <- mean(Qsim>rep(Q,n_sim))
return(list(Q=Q,pval=pval))	
}	
#' @title Legendre polynomials
#'
#' @description Computes the orthonormal Legendre polynomials on the unit interval
#' @param  x Numeric vector of points where the polynomials are evaluated
#' @param  m Integer indicates the largest polynomial degree to be computed
#' @return Numeric (m+1,length(x)) matrix whose j-th row contains
#' the evaluation at x of the Legendre polynomial of degree j-1
#' 
#' @export
poLegendre=function(x,m){
	pol=rep(1,length(x))
	if(m==0)return(pol)
	pol=rbind(pol,2*x-1)
	if(m==1)return(pol)
	for(i in 2:m)pol=rbind(pol,((2*i-1)*x*pol[i,]-(i-1)*pol[i-1,])/i)
	return(sqrt(2*0:m+1)*pol)	
}

# Residuals * Legendre polynomials
eps <- function(Y,p,m){dat <- data.frame(x=1:length(Y)/(length(Y)+1),y=Y)
	res=lm(y ~ poly(x,degree=p-1),data=dat)$residuals
#	sigma2=sum((Y[-1]-Y[-length(Y)])^2)/(2*length(Y)-2)
	 ep <- poLegendre(x,m+p)[0:m+p,] %*% res/sqrt(length(Y))  #  /sqrt(sigma2)
	 return(ep)
	}
	
sigma2 <- function(Y) sum((Y[-1]-Y[-length(Y)])^2)/(2*length(Y)-2)
	
# Matrix of the quadratic form
C <- function(m){
C <- matrix(0,m+1,m+1)
C[1,1] <- 1/3; C[2,2] <- 1/30
 for(j in 2:m) { C[j+1,j+1] <- 1/((2*j-1)*(2*j+3))
 	if(j+1 <= m) { C[j,j+2] <- -sqrt(C[j+1,j+1])/(4*j+2)
 		C[j+2,j] <- -sqrt(C[j+1,j+1])/(4*j+2)}
 		}
 		return(C)
}
	
TEPreg=function(Y,p,m,n_sim=1000){
	ep <- eps(Y,p,m)
	sig2 <- sigma2(Y)
	Cmat <- C(m)
	Q <- t(ep)%*%Cmat%*%ep/sig2
	Qsim <- sapply(1:n_sim,function(i){
		Ysim <- sqrt(sig2)*rnorm(length(Y))}
		)
	pval <- mean(Qsim>rep(Q,n_sim))
return(list(Q=Q,pval=pval))	
}	
	
