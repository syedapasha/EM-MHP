#----------------------------------------------
# EM algorithm for marked Hawkes-Laguerre model 
#----------------------------------------------

em_markHL = function(p, m, mpp, bet, T, eps) {

	M <- dim(mpp)[2]
	
	# covariate sample moments
	m_k <- sapply(0:m, function(k) sum((mpp[2,])^k)/M)

	L_arr <- NULL

	# browser()
	
	# compute Riemann-Stieltjes integral of phi at event times
	temp <- sapply(1:p, function(j) sapply(0:m, function(k) sapply(2:M, function(r) sum(((mpp[2,1:(r-1)])^k) * exp(-bet*(mpp[1,r] - mpp[1,1:(r-1)])) * (bet*(mpp[1,r] - mpp[1,1:(r-1)]))^(j-1)) * bet / gamma(j))), simplify="array")
	
	X <- sapply(1:p, function(j) rbind(rep(0,m+1), temp[,,j]), simplify="array")
	
	# faster way to compute integral of x on interval [0,T]
	dT <- T - mpp[1,]
	B <- t(sapply(1:p, function(j) sapply(0:m, function(k) sum((mpp[2,])^k) - sum(sapply(1:j, function(q) sum(exp(-bet*dT) * ((bet*dT)^(q-1)) * ((mpp[2,])^k)) / gamma(q) )))))


	#*** EM algorithm ***#

	# starting values of parameter vector (c, alf)
	cc <- runif(1,0,.1)
	alf <- as.matrix(rep(1/(p+1), p))
	b <- as.matrix(rep(1/(m+2), m+1))
	# normalization
	b_bar <- sum(sapply(0:m, function(k) b[k+1]*m_k[k+1]))
	b <- b / b_bar
	
	lam <- sapply(1:M, function(r) cc + t(alf) %*% t(X[r,,]) %*% b)						# intensity function evaluated at event times 
	
	L <- sum(log(lam)) - (cc*T + t(alf) %*% B %*% b)									# log-likelihood (ratio)
	
	pars <- NULL
	err <- 1																			# relative error

	while (err > eps) {
		
		#*** multiplicative updates ***#

		# c-update 
		cc <- cc * sum(1 / lam) / T
		# lam <- sapply(1:M, function(r) cc + t(alf) %*% t(X[r,,]) %*% b)					# update intensity function 
		

		A <- t(sapply(1:p, function(j) colSums(X[,,j] / replicate(m+1, lam))))

		# alf-update 
		grad_A <- A %*% b																# first piece of score function
		grad_B <- B %*% b																# second piece of score function
		
		alf <- alf * grad_A / grad_B
		# lam <- sapply(1:M, function(r) cc + t(alf) %*% t(X[r,,]) %*% b)					# update intensity function 


		# b-update 
		grad_A <- t(A) %*% alf															# first piece of score function
		grad_B <- t(B) %*% alf															# second piece of score function

		b <- b * grad_A / grad_B
		# normalization	
		b_bar <- sum(sapply(0:m, function(k) b[k+1]*m_k[k+1]))
		b <- b / b_bar
		lam <- sapply(1:M, function(r) cc + t(alf) %*% t(X[r,,]) %*% b)					# update intensity function 

		
		# compute log-likelihood (ratio) iterate
		L_old <- L
		L <- sum(log(lam)) - (cc*T + t(alf) %*% B %*% b)
	
		err <- abs((L - L_old) / L)
		
		pars$c <- c(pars$c, cc)
		pars$alf <- cbind(pars$alf, alf)
		pars$b <- cbind(pars$b, b)
		pars$b_norm <- c(pars$b_norm, b_bar)
		pars$L <- c(pars$L, L)																		# log-likelihood estimates

	}
	
	return(pars)	
}





#------------------------------------------
# EM algorithm for a vector Poisson process 
#------------------------------------------

em_vPoi = function(pp, T) {

	M <- sapply(pp, length)
	d <- length(pp)

	cc <- sapply(1:d, function(k) M[k] / T)
	L  <- sapply(1:d, function(k) M[k]*log(cc[k]) - cc[k]*T)
	
	pars <- NULL
	pars$c <- cc
	pars$L <- L
	return(pars)
}
