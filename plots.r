# plots
plot_eps = function(fname) {
	postscript(file=paste(fname,".eps",sep=""), onefile=FALSE, horizontal=FALSE, width=4, height=4, paper="special", family="Times")
	# Trim off excess margin space (bottom, left, top, right)
	par(mar=c(3, 2.9, 0.2, 0.7))
	# Trim off excess outer margin space (bottom, left, top, right)
	par(oma=c(0,0,0,0))
	# Trim off excess space for label and ticks (label, ticks, line)
	par(mgp=c(1.8,0.6,0))
	# lty: line styles (1=solid, 2=dash, 3=dot, 4=dash-dot)
	# lab: (# of x-ticks, # of y-ticks, len of ticks), approximately
	# lwd: line-width
	# cex.lab: fontsize scaling-factor for labels
}
# plot(xxyyzz, xlab="x-label", ylab="y-label", xlim=c(0, 120), ylim=c(0, 50), lty=1:4, lab=c(10, 7, 5), lwd=2, cex.lab=1.3)
# # cex: fontsize scaling-factor for legends
# legend("topright", c("Legend 1", "Legend 2", "Legend 3", "Legend 4"), lty=1:4, lwd=2, cex=1.05)
# dev.off()




# plot incremental counts
plot_inc = function(dN, del) {

    plot_eps("inc")
    par(mar=c(2.9, 1.8, 1.5, 0.6))

	N <- length(dN)
    plot(del*(1:N), dN, type="l", cex.axis=1.5, cex.lab=1.6, cex.main=1.8, xlab="Time (s)", ylab="", main="Incremental Counts")
	
    dev.off()
}


# plot covariate data
plot_cov = function(w) {

    plot_eps("cov")
    par(mar=c(2.9, 1.8, 1.5, 0.9))

    plot(w, type="l", cex.axis=1.5, cex.lab=1.6, cex.main=1.8, xlab=expression(r), ylab="", main=TeX(r'(Covariate Data $v_r$)', bold=TRUE))
	
    dev.off()
}



# plot stochastic intensity
plot_si = function(Tr, lam, fname="si_sim") {

    plot_eps(fname)
    par(mar=c(2.9, 1.8, 1.7, 0.7))

    plot(Tr, lam, type="l", cex.axis=1.5, cex.lab=1.6, cex.main=1.8, xlab="Time (s)", ylab="", main=TeX(r'(Stochastic Intensity $\lambda(t)$)', bold=TRUE))
	
    dev.off()
}



plot_L = function(L) {

	plot_eps("LR")
	par(mar=c(2.8, 1.8, 1.5, .3)) 

	plot(L, type="l", cex=0.6, pch=15, lty=1, lwd=2, xlab=("Iteration #"), ylab="", , main="log-Likelihood", cex.axis=1.5, cex.lab=1.6, cex.main=1.8)

	dev.off()
}



# scalar QQ-plot
plot_QQ = function(pp, fname, title="Q-Q Plot") {

	plot_eps(fname)
	par(mar = c(3, 3, 1.5, 1.2))

	s <- seq(0.01, 0.99, 0.01)
	len <- length(s)

	# simulate unit rate Poisson process
	poiss <- sim_pois(pp[length(pp)], 1)		
	qp <- quantile(poiss, probs = s)
	qpp <- quantile(pp, probs = s) 
	
	plot(qp, qpp, type="l", lwd=1, cex.axis=1.5, cex.lab=1.6, cex.main=1.8, xlab="Theoretical Quantiles", ylab="Sample Quantiles", main=title)
	lines(0:tail(poiss,1), 0:tail(poiss,1), type="l", lty=2, lwd=1)  
	
	dev.off()
}



# plot H and E(g(V))
plot_HS = function(H, mV) {
  
	plot_eps("HS")
	par(mar=c(2.8, 1.8, 1.7, 0.4))

	dat <- cbind(H, mV)
	matplot(dat, type="l", lty=1, lwd=c(2,1), col="black", cex.axis=1.5, cex.lab=1.6, cex.main=1.8, xlab="Iteration #", ylab="", main="Hawkes Stability")
	legend("topright", c(TeX(r'($H$)'), TeX(r'($m_V$)')), cex=1.6, lty=1, lwd=c(2,1))

	dev.off()
}


# plot H and E(g(V)) histograms
plot_HS_hist = function(H, mV) {
  
	plot_eps("HS_hist")
	par(mar=c(2.8, 1.8, 1.7, 0.4))

	hist(H, breaks='FD', xlim=c(min(min(H),min(m_V)),max(max(H),max(m_V))), col="gray", cex.axis=1.5, cex.lab=1.6, cex.main=1.8, xlab="", ylab="", main=TeX(r'(Distribution of $H$ and $m_V$)'))
	
	hist(m_V, breaks='FD', xlim=c(min(min(H),min(m_V)),max(max(H),max(m_V))), col = rgb(0,0,1,0.5), add=T)
	legend("topright", c(TeX(r'($H$)'), TeX(r'($m_V$)')), col=c(rgb(1,0,0,0.5), rgb(0,0,1,0.5)), cex=1.6, , pt.cex=2, pch=15)

	dev.off()
}



# HIR plot
plot_hir = function(u, h) {
  
	plot_eps("h")
	par(mar=c(2.9, 1.8, 1.8, 0.2))
  
	matplot(u, h, type="l", lty=1, lwd=c(1,2), col="black", ylim=c(0,max(h)), cex.axis=1.5, cex.lab=1.6, cex.main=1.8, xlab="Time (s)", ylab="", main=TeX(r'(HIR $h(t)$)'))
	legend("topright", c(TeX(r'($h(t)$)'), TeX(r'($\hat{h}(t)$)')), cex=1.6, lty=1)

	dev.off()	
}



# plot bic heatmap
plot_bic = function(bic) {

	library(plot3D)
	plot_eps("bic")
	par(mar=c(2.8, 2.9, 1.5, 3))

	p <- dim(bic)[1]
	m <- dim(bic)[2]

	image2D(bic, x=1:p, y=1:m, col=jet2.col(100), rasterImage=TRUE, contour=list(col=jet.col(100), labcex=1.3, lwd=1), colkey=list(cex.clab=1.8, cex.axis=1.5), xlab=expression(p), ylab=expression(m), clab="BIC", cex.axis=1.5, cex.lab=1.6)
	
	dev.off()

}



# boxplot to show standard errors in MLEs
plot_box = function(res, true) {
  
	plot_eps("box")
	par(mar=c(1.6, 1.8, 1.6, 0.3))

	nam <- c(TeX(r'($c$)'), TeX(r'($\alpha_1$)'), TeX(r'($\alpha_2$)'), TeX(r'($\alpha_3$)'), TeX(r'($\alpha_4$)'), TeX(r'($b_o$)'), TeX(r'($b_1$)'), TeX(r'($b_2$)'), TeX(r'($b_3$)'))

	boxplot(res, names=nam, cex.axis=1.5, cex.main=1.8, ylab="", main="Box Plots")
	lines(true, type="p", pch="o", col="red")

	dev.off()
}
