#-------------------------------------------------------
# time transformation for marked Hawkes-Laguerre process
#-------------------------------------------------------

residual_markHL <- function(mpp, cc, alf, bet, b) {

	p <- length(alf)
	M <- dim(mpp)[2]
	
	tau <- c(cc*mpp[1,1], sapply(2:M, function(r) cc*mpp[1,r] + sum(t(alf %o% b) * sapply(1:p, function(j) sapply(0:m, function(k) sum(((mpp[2,1:(r-1)])^k) * (1 - exp(-bet*(mpp[1,r] - mpp[1,1:(r-1)])) * .rowSums(sapply(1:j, function(q) ((bet*(mpp[1,r] - mpp[1,1:(r-1)]))^(q-1)) / gamma(q), simplify="array"), r-1, j))))))))

	return(tau)
}
