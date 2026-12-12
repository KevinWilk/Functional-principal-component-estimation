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

source("https://raw.githubusercontent.com/KevinWilk/Beyond-average-warming/main/Mod_biLocPol.R")
source("functions.R")

###########################################################
# Cross Validation of covariance kernel estimation   ######
###########################################################

n.seq  = c(50,100,200,350,500)
p.seq  = c(15,25,50,75,100,125,150)
p.eval = 200  #(for Simpson rule)
N      = 1000 # number of repitions  

# Parameter OU Process
theta = 3; sigma = 2

# Standard deviation for additional errors
sd = 1

x.eval.grid = 0:p.eval/p.eval

####### bandwidth selection######################################################
H = lapply(1:length(p.seq), function(l){seq(1, max(0.05,3/p.seq[l]), -0.05)})####
#################################################################################




bw.list   = matrix(NA, nrow = length(p.seq), ncol = length(n.seq),
                   dimnames = list(paste0("p = ", p.seq),paste0("n = ", n.seq))) |>  as.data.frame()
#bw.list   = readRDS(paste0("Results/covariance/CV_bw_list.rds"))


options(future.globals.maxSize = 64 * 1024^3) 
plan(multisession, workers = 60)               


for(i in 1:3){
for(j in 1:5){ 

    ################
    # p = 15,25,50 #
    ################  

  bw.sample = cv.sim.cov( N, n.seq[j], p.seq[i], H[[i]], 
                          K = 5, m = 1, w.parallel = T, 
                          f = mu0, r.process = OU, process.arg = list(alpha = theta, sigma = sigma), eps.arg = list(mean = 0, sd = sd)) 
  bw.list[i,j] = mean(bw.sample$h.min) 
  
  saveRDS(bw.list,   paste0("Results/covariance/CV_bw_list.rds") )
  saveRDS(bw.sample, paste0("Results/covariance/CV_list_n",n.seq[j],"_p",p.seq[i],".rds") )
}
}



options(future.globals.maxSize = 64 * 1024^3) 
plan(multisession, workers = 30)               

for(i in c(4)){
for(j in 1:5){ 
    
    ##########
    # p = 75 #
    ##########  
  
  bw.sample = cv.sim.cov( N, n.seq[j], p.seq[i], H[[i]], 
                          K = 5, m = 1, w.parallel = T, 
                          f = mu0, r.process = OU, process.arg = list(alpha = theta, sigma = sigma), eps.arg = list(mean = 0, sd = sd)) 
  bw.list[i,j] = mean(bw.sample$h.min) 
  
  saveRDS(bw.list,   paste0("Results/covariance/CV_bw_list.rds") )
  saveRDS(bw.sample, paste0("Results/covariance/CV_list_n",n.seq[j],"_p",p.seq[i],".rds") ) 
}
}


options(future.globals.maxSize = 64 * 1024^3) 
plan(multisession, workers = 15)               

for(i in c(5)){
for(j in 1:5){ 
    
    ###########
    # p = 100 #
    ###########
  
  bw.sample = cv.sim.cov( N, n.seq[j], p.seq[i], H[[i]], 
                          K = 5, m = 1, w.parallel = T, 
                          f = mu0, r.process = OU, process.arg = list(alpha = theta, sigma = sigma), eps.arg = list(mean = 0, sd = sd)) 
  bw.list[i,j] = mean(bw.sample$h.min) 
  
  saveRDS(bw.list,   paste0("Results/covariance/CV_bw_list.rds") )
  saveRDS(bw.sample, paste0("Results/covariance/CV_list_n",n.seq[j],"_p",p.seq[i],".rds") ) 
}
}




options(future.globals.maxSize = 64 * 1024^3) 
plan(multisession, workers = 10)               

for(i in c(6)){
for(j in 1:5){ 
    
    ###########
    # p = 125 #
    ###########
  
  bw.sample = cv.sim.cov( N, n.seq[j], p.seq[i], H[[i]], 
                          K = 5, m = 1, w.parallel = T, 
                          f = mu0, r.process = OU, process.arg = list(alpha = theta, sigma = sigma), eps.arg = list(mean = 0, sd = sd)) 
  bw.list[i,j] = mean(bw.sample$h.min) 
  
  saveRDS(bw.list,   paste0("Results/covariance/CV_bw_list.rds") )
  saveRDS(bw.sample, paste0("Results/covariance/CV_list_n",n.seq[j],"_p",p.seq[i],".rds") )
}
}



options(future.globals.maxSize = 64 * 1024^3) 
plan(multisession, workers = 5)               

for(i in c(7)){
for(j in 1:5){ 
    
    ###########
    # p = 125 #
    ###########
  
  bw.sample = cv.sim.cov( N, n.seq[j], p.seq[i], H[[i]], 
                          K = 5, m = 1, w.parallel = T, 
                          f = mu0, r.process = OU, process.arg = list(alpha = theta, sigma = sigma), eps.arg = list(mean = 0, sd = sd)) 
  bw.list[i,j] = mean(bw.sample$h.min) 
  
  saveRDS(bw.list,   paste0("Results/covariance/CV_bw_list.rds") )
  saveRDS(bw.sample, paste0("Results/covariance/CV_list_n",n.seq[j],"_p",p.seq[i],".rds") )  
}
}
