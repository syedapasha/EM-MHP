#------------------------------------------
# simulate a marked Hawkes-Laguerre process
#------------------------------------------
 
sim_markHL = function(T, cc, alf, bet, lam_o, b) {

	p <- length(alf)
	m <- length(b) - 1

	# moments
	EV <- sapply(0:m, function(k) factorial(k)/((lam_o)^k))
	g <- sum(sapply(0:m, function(k) b[k+1]*EV[k+1]))
	
	
	pp <- NULL								# event times 
	v <- NULL								# event covariates 

	#*** initialization ***
	lam <- cc								# intensity at time 0
	lam_s <- lam

	#*** first event ***
	s <- -log(runif(1)) / lam_s
	w <- -log(runif(1)) / lam_o
	
	pp <- c(pp, s)
	v <-  c(v, w)
	

	bProceed <- 1
	while (s<T & bProceed==1) {
	
		bProceed <- 0	
		
		#*** general routine ***
		#*** update maximum intensity ***
		
		# compute Riemann-Stieltjes (RS) integral at event time s
		len <- sum(pp < s)
		
		if (len) {
			
			dT <- s - pp[1:len]
			X <- t(sapply(1:p, function(j) sapply(0:m, function(k) sum(((v[1:len])^k) * exp(-bet*dT) * ((bet*dT)^(j-1))) * bet / gamma(j))))
		}
		
		else X <- replicate(m+1, rep(0,p))	
		
		
		lam <- cc + sum(t(alf) %*% X %*% b)
		lam_s <- lam + alf[1] * bet * g
		
		while (s<T & bProceed==0) {

			#*** new event ***
			s <- s - log(runif(1)) / lam_s
			w <- -log(runif(1)) / lam_o

			#*** rejection test ***

			# compute the RS integral of stochastic component of intensity at the new event time s
			len <- sum(pp < s)
			dT <- s - pp[1:len]
			X <- t(sapply(1:p, function(j) sapply(0:m, function(k) sum(((v[1:len])^k) * exp(-bet*dT) * ((bet*dT)^(j-1))) * bet / gamma(j))))

			lam <- cc + sum(t(alf) %*% X %*% b)

			D <- runif(1)
			if (s<T & D <= lam/lam_s) {
			
				pp <- c(pp, s)
				# print(s)
				v <-  c(v, w)
		
				bProceed <- 1
			}
			else lam_s = lam
		}
	}
	return(rbind(pp, v))
}





#---------------------------
# simulate a Poisson process
#---------------------------

sim_pois = function(T, lam) {
 
	pp <- 0
	len <- 1

	while (pp[len] < T) {
		U <- runif(1)
		pp[len+1] <- pp[len] - log(U)/lam
		len <- len + 1
	}
	
	pp <- pp[2:(length(pp)-1)]
	
	return(pp)	
}
