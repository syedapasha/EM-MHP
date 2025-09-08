#---------------
# Generate plots 
#---------------
library(latex2exp)


#*** incremental counts
nbins = 100						# number of time bins
sz <- ceiling(T / nbins)		# bin size
pp <- mpp[1,mpp[1,]<T]
len <- length(pp)
N <- ceiling(T / sz)			# number of partitions

dN <- rep(0, N)					# incremental counts

for (r in 1:len) {

	ix <- round(as.numeric(pp[r]) / sz)
	dN[ix] = dN[ix] + 1
}	

plot_inc(dN, sz)


#*** plot event covariate data
plot_cov(mpp[2,])



#*** residual analysis to validate simulated data
tau <- residual_markHL(mpp, cc, alf, bet, b)

# QQ-plot 
plot_QQ(tau, "qq_sim")


#*** stochastic intensity  

# compute Riemann-Stieltjes integral of phi at event times
temp <- sapply(1:p, function(j) sapply(0:m, function(k) sapply(2:M, function(r) sum(((mpp[2,r])^k) * exp(-bet*(mpp[1,r] - mpp[1,1:(r-1)])) * (bet*(mpp[1,r] - mpp[1,1:(r-1)]))^(j-1)) * bet / gamma(j))), simplify="array")
	
X <- sapply(1:p, function(j) rbind(rep(0,m+1), temp[,,j]), simplify="array")

lam <- sapply(1:M, function(r) cc + t(alf) %*% t(X[r,,]) %*% b)						# intensity function evaluated at event times 

# plot intensity function
plot_si(mpp[1,], lam, "si_sim")

