##################################################################################
#############  Simulation  #######################################################
##################################################################################

library(MASS)
library(ggplot2)
library(locpol)
library(interp)
library(stats)
library(future.apply)
library(parallel)
library(biLocPol)
library(plotly)
library(tidyr)
library(crayon)
library(future)
library(hms)
library(dplyr)
library(tibble)
library(gridExtra)

source("Mod_biLocPol.R")
source("functions.R")

######################################################
# For k = 1,2: functions of analytical solution ######
######################################################

n.seq  = c(50,100,200,350,500)
p.seq  = c(15,25,50,75,100,125,150)
p.eval = 200 #(for Simpson rule)
N      = 1000 # number of repitions  

# Parameter OU Process
theta = 3; sigma = 2

# Standard deviation for additional errors
sd = 1

x.eval.grid = 0:p.eval/p.eval

bw.list   = readRDS(paste0("Results/covariance/CV_bw_list1.rds"))



options(future.globals.maxSize = 64 * 1024^3) 
plan(multisession, workers = 20)               # p > 100 only 20 workers



#############################
# supnorm error eigenvector #
#############################

for(i in 1:7){
for(j in 1:5){ 
    
    ####################
    # Trapezoidal rule #
    ####################
    
    # phi_1
    optim1 = h.optim(N, n.seq[j], p.seq[i], p.eval, bw.list[i,j], 
                    k = 1, m = 1, w.parallel = T, 
                    f = mu0, r.process = OU, process.arg = list(alpha = theta, sigma = sigma), eps.arg = list(mean = 0, sd = sd),
                    quadrature = "trapezoidal")  

    # phi_2
    optim2 = h.optim(N, n.seq[j], p.seq[i], p.eval, bw.list[i,j], 
                    k = 2, m = 1, w.parallel = T, 
                    f = mu0, r.process = OU, process.arg = list(alpha = theta, sigma = sigma), eps.arg = list(mean = 0, sd = sd),
                    quadrature = "trapezoidal")   
    
    optim = list(eigfunc_1 = optim1, eigfunc_2 = optim2)
    saveRDS(optim, paste0("Results/eigenvector/cross validated sup error/Trapez_p_",p.seq[i],"_n_",n.seq[j],"_CV.rds") )
    
    print(paste0("Trapezoidal rule done: p = ",p.seq[i], " and n = ",n.seq[j]))
    

    ################
    # Simpson rule #
    ################

    # phi_1
    optim1 = h.optim(N, n.seq[j], p.seq[i], p.eval, bw.list[i,j], 
                    k = 1, m = 1, w.parallel = T, 
                    f = mu0, r.process = OU, process.arg = list(alpha = theta, sigma = sigma), eps.arg = list(mean = 0, sd = sd),
                    quadrature = "Simpson")  

    # phi_2
    optim2 = h.optim(N, n.seq[j], p.seq[i], p.eval, bw.list[i,j], 
                    k = 2, m = 1, w.parallel = T, 
                    f = mu0, r.process = OU, process.arg = list(alpha = theta, sigma = sigma), eps.arg = list(mean = 0, sd = sd),
                    quadrature = "Simpson")    
    
    optim = list(eigfunc_1 = optim1, eigfunc_2 = optim2)
    saveRDS(optim, paste0("Results/eigenvector/cross validated sup error/Simpson_p_",p.seq[i],"_n_",n.seq[j],"_CV.rds") )

    print(paste0("Simpson rule done: p = ",p.seq[i], " and n = ",n.seq[j]))
    
}
}



#####################
#  error eigenvalue #
#####################

for(i in 1:7){
for(j in 1:5){    
    
    ####################
    # Trapezoidal rule #
    ####################
    
    optim1 = h.optim(N, n.seq[j], p.seq[i], p.eval, bw.list[i,j], 
                     k = 1, m = 1, w.parallel = T, 
                     f = mu0, r.process = OU, process.arg = list(alpha = theta, sigma = sigma), eps.arg = list(mean = 0, sd = sd),
                     quadrature = "trapezoidal", supnorm = "eigenvalue")  

    optim2 = h.optim(N, n.seq[j], p.seq[i], p.eval, bw.list[i,j], 
                     k = 2, m = 1, w.parallel = T, 
                     f = mu0, r.process = OU, process.arg = list(alpha = theta, sigma = sigma), eps.arg = list(mean = 0, sd = sd),
                     quadrature = "trapezoidal", supnorm = "eigenvalue")  

    optim = list(eigval_1 = optim1, eigval_2 = optim2)
    
    saveRDS(optim, paste0("Results/eigenvalue/cross validated error/Trapez_p_",p.seq[i],"_n_",n.seq[j],"_CV.rds") )
    print(paste0("Trapezoidal rule done: p = ", p.seq[i], " and n = ", n.seq[j]))


    
    ################
    # Simpson rule #
    ################
    
    optim1 = h.optim(N, n.seq[j], p.seq[i], p.eval, bw.list[i,j], 
                     k = 1, m = 1, w.parallel = T, 
                     f = mu0, r.process = OU, process.arg = list(alpha = theta, sigma = sigma), eps.arg = list(mean = 0, sd = sd),
                     quadrature = "Simpson", supnorm = "eigenvalue")  

    optim2 = h.optim(N, n.seq[j], p.seq[i], p.eval, bw.list[i,j], 
                     k = 2, m = 1, w.parallel = T, 
                     f = mu0, r.process = OU, process.arg = list(alpha = theta, sigma = sigma), eps.arg = list(mean = 0, sd = sd),
                     quadrature = "Simpson", supnorm = "eigenvalue")  

    optim = list(eigval_1 = optim1, eigval_2 = optim2)
    
    saveRDS(optim, paste0("Results/eigenvalue/cross validated error/Simpson_p_",p.seq[i],"_n_",n.seq[j],"_CV.rds") )
    print(paste0("Simpson rule done: p = ", p.seq[i], " and n = ", n.seq[j]))
}
}



plan(sequential)