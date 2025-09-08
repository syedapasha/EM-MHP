#------------------------------------
# Model fitting marked Hawkes process
#------------------------------------

rm(list = ls(all = TRUE))
# set working directory, include packages and source files
setwd(getwd())

library(doParallel)
library(foreach)
library(latex2exp)

source("data_gen.r")
source("em.r")
source("residual.r")
source("../plots.r")



# simulation setting 
d <- c(1)									# point process dimension
p <- c(4)									# number of Laguerre basis
m <- c(3)									# number of polynomials - 1 to represent g(v) 

cc <- rep(.1,d)								# background rates
rho <- c(.9)									# normalization constant

T <- c(5000)								# simulation time

eps <- c(1e-9)								# stopping threshold 


# HIR specification
bet <- c(1)									# 1/time constant
alf <- sapply(1:p, function(j) 1.5^j)
alf <- rho * alf / sum(alf)



# event covariate specification for simulation

# p_o(w) = Exp(\lam_o) 
lam_o <- c(1)

# g(w) = polynomial of degree m 
b <- sapply(0:m, function(k) (1/1.3)^k)

# moments
EV <- sapply(0:m, function(k) factorial(k)/((lam_o)^k))
# normalization
b_bar <- sum(sapply(0:m, function(k) b[k+1]*EV[k+1]))
b <- b / b_bar



#-----------------------------------------
#*** simulation and residual analysis ***#
#-----------------------------------------
# cat("\n Starting simulation...")
# mpp <- sim_markHL(T, cc, alf, bet, lam_o, b)

# load("mpp.Rdata")
# M <- dim(mpp)[2]
# cat("Counts=", M,"\n")

# source("gen_mpp_plots.r")

# browser()

# save(mpp, file="mpp.RData")



#--------------------------------------------
#*** model fitting and residual analysis ***#
#--------------------------------------------

p <- c(4)									# number of Laguerre basis for estimation
m <- c(3)									# number of polynomials - 1 to represent g(v) for estimation

load("mpp.RData")


cat("\n Starting EM algorithm...")
pars <- em_markHL(p, m, mpp, bet, T, eps)


nIter <- length(pars$c)						# number of iterations

# maximum likelihood estimates
c_hat <- pars$c[nIter]
alf_hat <- pars$alf[,nIter]
b_hat <- pars$b[,nIter]

browser()

# residual analysis for goodness-of-fit
#--------------------------------------
tau <- residual_markHL(mpp, c_hat, alf_hat, bet, b_hat)

# QQ-plot 
plot_QQ(tau, "qq_fit")



nIter <- min(nIter, 100)								# number of iterations to plot

# plot log-likelihood (ratio) iterates
#-------------------------------------
plot_L(pars$L[1:nIter])



# Hawkes stability term
H <- colSums(pars$alf[,1:nIter]) 


# covariate sample moments m_k and m_V = E(g(V))
M <- dim(mpp)[2]
m_k <- sapply(0:m, function(k) sum((mpp[2,])^k)/M)
m_V <- sapply(1:nIter, function(i) sum(sapply(0:m, function(k) pars$b[k+1,i]*m_k[k+1])))


# plot H and m_V = Eg(V)   
#-----------------------
# plot_HS(H[1:nIter], m_V[1:nIter])
plot_HS(H[1:nIter], pars$b_norm[1:nIter])



# h(t) for simulated and fitted marked Hawkes-Laguerre (HL) model 
#----------------------------------------------------------------
u <- seq(0, 10, by=.1)
phi <- sapply(1:p, function(j) exp(-bet*u) * ((bet*u)^(j-1)) * bet / gamma(j))
h <- phi %*% cbind(alf, alf_hat)


# HIR plot
plot_hir(u, h)


# stochastic intensity based on MLE
#----------------------------------
# lam <- sapply(1:M, function(r) c_hat + t(alf_hat) %*% t(X[r,,]) %*% b_hat)						# intensity function evaluated at event times 

# plot intensity function
# plot_si(mpp[1,], lam, "si_fit")


cat("c\n")
cat(cc, "\n", c_hat)
cat("alpha")
cat(alf, "\n", alf_hat)
cat("b")
cat(b, "\n", b_hat)
