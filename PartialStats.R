suppressPackageStartupMessages({
suppressWarnings({
library(Iso)
library(cir)
library(foreach)
library(doParallel)
})
})

lad <- function(p, target = 0.3, reverse = FALSE){
  min_lad <- min(abs(p - target), na.rm = TRUE)
  candidates <- which(abs(p - target) == min_lad)
  if(!all(p[candidates] %in% p[candidates[1]])){candidates <- candidates[p[candidates] <= target]}
  if((p[candidates[1]] <= target) %in% !reverse){
    return(max(candidates))
  } else {
    return(min(candidates))
  }
}

hpd <- function(samp, conf = 0.95){
  samp <- sort(samp)
  wind <- ceiling(length(samp)*conf)
  len <- c()
  for(j in 1:(length(samp)-wind)){
    len[j] <- samp[wind+j] - samp[j]
  }
  out <- which.min(len)
  return(c(lower = samp[out], upper = samp[out+wind]))
}

lee_cheung_skeleton <- function(indif_interval, phi, D){
  prior_mtd <- ceiling((D+1)/2)
  out <- numeric(D)
  out[prior_mtd] <- phi
  if(prior_mtd < D){for(i in (prior_mtd+1):D){out[i] <- exp(log(phi + indif_interval)/log(phi - indif_interval)*log(out[i-1]))}}
  if(prior_mtd > 1){for(i in (prior_mtd-1):1){out[i] <- exp(log(phi - indif_interval)/log(phi + indif_interval)*log(out[i+1]))}}
  return(out)
}

lee_cheung_multi_skeleton <- function(indif_interval, phi, D){
  prior_mtd <- ceiling((D+1)/2)
  out <- numeric(D)
  out[prior_mtd] <- 1-sqrt(1-phi)
  if(prior_mtd < D){for(i in (prior_mtd+1):D){out[i] <- 1 - exp(log((1 - phi - indif_interval)/sqrt(1 - phi))/log((1 - phi + indif_interval)/sqrt(1 - phi))*log(1 - out[i-1]))}}
  if(prior_mtd > 1){for(i in (prior_mtd-1):1){out[i] <- 1 - exp(log((1 - phi + indif_interval)/sqrt(1 - phi))/log((1 - phi - indif_interval)/sqrt(1 - phi))*log(1 - out[i+1]))}}
  return(out)
}

files <- list.files(path = "output/Distributions/", full.names = TRUE)[as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))]

for(file in files){
  print(file)
  data <- read.csv(file)
  D1 <- as.numeric(strsplit(split = "_d|_n|-", file)[[1]][2])
  D2 <- as.numeric(strsplit(split = "_d|_n|-", file)[[1]][3])
  DT <- D1*D2
  blocks <- lapply(1:(1 + nrow(data) %/% 2000), \(x)(1:nrow(data))[1 + 1:nrow(data) %/% 2000 == x])
  for(block in blocks){
    print(block[1])
    cl <- makeCluster(50, outfile="temp/a_parallel.txt") 
    registerDoParallel(cl)
    clusterEvalQ(cl, setwd("~/Dissertation/MTD-Selection"))
    if(.Platform$OS.type == "windows") clusterEvalQ(cl, .libPaths("C:/Users/Work/AppData/Local/R/win-library/4.2"))
    clusterExport(cl, setdiff(ls(), "cl"))
    PartialStat_data <- foreach(i = block, .inorder = FALSE, .packages = c("Iso", "cir", "doParallel", "foreach"), .combine = rbind) %dopar% {
      row <- data[i,]
      names(row) <- c(paste0("y",1:DT), paste0("n",1:DT), "mult")
      y <- as.integer(row[1:DT])
      n <- as.integer(row[DT + 1:DT])
      miss <- which(n==0)
      
      ## LAD
      p <- y/n
      row["mtd_lpt"] <- lad(p)
      row["mtd_lrpt"] <- lad(p, reverse = TRUE)
      row[paste0("pe_obs_",1:DT)] <- p
      row[paste0("ci_beta_l_",1:DT)] <- qbeta(0.05, y + 1, n - y + 1)
      row[paste0("ci_beta_u_",1:DT)] <- qbeta(0.95, y + 1, n - y + 1)
      if(any(n==0)) row[paste0("ci_beta_l_",miss)] <- NaN
      if(any(n==0)) row[paste0("ci_beta_u_",miss)] <- NaN
      ## Isotonic Regression
      if(D2 > 1){
        p <- round(c(biviso(y = matrix(ifelse(n == 0, 0, y/n), nrow = D1, ncol = D2), 
                      w = matrix(ifelse(n == 0, 1e-5, n), nrow = D1, ncol = D2), 
                      ncycle = 5000000, eps = 1e-7, eps2 = 1e-7)), digits = 6)
      } else {
        p <- round(pava(ifelse(n == 0, 1, y/n), w = n), digits = 6)
      }
      p[miss] <- NaN
      row["mtd_ipt"] <- lad(p)
      row["mtd_irpt"] <- lad(p, reverse = TRUE)
      row[paste0("pe_iso_",1:DT)] <- p
      
      if(sum(!is.nan(p)) > 1 & D2 == 1){
        ir_ci <- morrisCI(y, n, p, conf = 0.9, narrower = FALSE)
        ir_ci[miss,] <- NaN
        row[paste0("ci_morris_l_",1:DT)] <- ir_ci[,"lcl"]
        row[paste0("ci_morris_u_",1:DT)] <- ir_ci[,"ucl"]
      } else {
        row["ci_morris_l_1"] <- qbeta(0.05, y[1], n[1] - y[1] + 1)
        row["ci_morris_u_1"] <- qbeta(0.95, y[1] + 1, n[1] - y[1])
        row[paste0("ci_morris_l_",2:DT)] <- NaN
        row[paste0("ci_morris_u_",2:DT)] <- NaN
      }
      
      ## Bias Correction
      p <- (y+0.3)/(n+1)
      p[miss] <- NaN
      row["mtd_bclad"] <- lad(p)
      row[paste0("pe_bcobs_",1:DT)] <- p
      
      if(D2 > 1){
        p <- round(c(biviso(y = matrix(ifelse(n == 0, 0, (y+0.3)/(n+1)), nrow = D1, ncol = D2),
                      w = matrix(ifelse(n == 0, 1e-5, n), nrow = D1, ncol = D2),
                      ncycle = 5000000, eps = 1e-7, eps2 = 1e-7)), digits = 6)
      } else {
        p <- round(pava(ifelse(n == 0, 1, (y+0.3)/(n+1)), w = n), digits = 6)
      }
      p[miss] <- NaN
      row["mtd_bciso"] <- lad(p)
      row[paste0("pe_bciso_",1:DT)] <- p
      
      # Centered Isotonic Regression
      if(D2 > 1){
        p <- NaN
        row[paste0("ci_cir_l_",1:DT)] <- NaN
        row[paste0("ci_cir_u_",1:DT)] <- NaN
      } else {
        p <- cirPAVA(ifelse(n == 0, 1, y/n), w = n)
        p[miss] <- NaN
        row["mtd_cir"] <- lad(p)
        row[paste0("pe_cir_",1:DT)] <- p
        if(sum(!is.nan(p)) > 1){
          cir_ci <- morrisCI(y, n, p, conf = 0.9, narrower = TRUE)
          cir_ci[miss,] <- NaN
          row[paste0("ci_cir_l_",1:DT)] <- cir_ci[,"lcl"]
          row[paste0("ci_cir_u_",1:DT)] <- cir_ci[,"ucl"]
        } else {
          za <- qnorm(0.05)
          morris_l <- qbeta(0.05, y[1], n[1] - y[1] + 1)
          morris_u <- qbeta(0.95, y[1] + 1, n[1] - y[1])
          wilson_l <- (y[1]/n[1]+ za^2/(2*n[1]) + za*sqrt((y[1]/n[1]*(1-y[1]/n[1])+za^2/(4*n[1]))/n[1]))/(1+za^2/n[1])
          wilson_u <- (y[1]/n[1]+ za^2/(2*n[1]) - za*sqrt((y[1]/n[1]*(1-y[1]/n[1])+za^2/(4*n[1]))/n[1]))/(1+za^2/n[1])
          row["ci_cir_l_1"] <- max(morris_l, wilson_l)
          row["ci_cir_u_1"] <- min(morris_u, wilson_u)
          row[paste0("ci_cir_l_",2:DT)] <- NaN
          row[paste0("ci_cir_u_",2:DT)] <- NaN
        }
      }
      # CRM - Power Model
      if(D2 > 1){
        multi_indif_interval1 <- 0.08*(D1 == 4) + 0.06*(D1 == 5) + 0.06*(D1 == 6)
        multi_indif_interval2 <- 0.10*(D1 == 4) + 0.10*(D1 == 5) + 0.08*(D1 == 6)
        d1 <- rep(lee_cheung_multi_skeleton(indif_interval = multi_indif_interval1, 0.3, D = D1), D2)
        d2 <- rep(lee_cheung_multi_skeleton(indif_interval = multi_indif_interval2, 0.3, D2), each = D1)
        data_file <- paste0("temp/data",i,basename(file),".json")
        out_file <- paste0("temp/mcmc", i,basename(file),".csv")
        cat("{\n\"D\" : ", DT, ",\n\"y\" : [", paste0(y, collapse = ","),"],\n\"n\" : [", paste0(n, collapse = ","),"],\n\"d1\" : [", paste0(d1, collapse = ","),"],\n\"d2\" : [", paste0(d2, collapse = ","), "]\n}", file = data_file, sep = "")
        
        system(command = paste0(ifelse(.Platform$OS == "windows", "stan_files\\multi_crm_power.exe", "stan_files/multi_crm_power.out"), " method=sample num_samples=5000 num_warmup=5000 output file=", out_file, " refresh=0 data file=", data_file), ignore.stdout = TRUE)
        par_samps <- read.csv(out_file, comment.char = "#")[,c("alpha", "beta")]
        
        p_plug <- 1-(1-d1)^mean(par_samps[,1])*(1-d2)^mean(par_samps[,2])
        p_samps <- sapply(1:DT, \(i) 1-(1-d1[i])^par_samps[,1]*(1-d2[i])^par_samps[,2])
        p_post <- colMeans(p_samps)
      } else {
        d <-  lee_cheung_skeleton(indif_interval = ifelse(D1 < 5, 0.05, 0.04), phi = 0.3, D = D1)
        uid <- paste(y,n,  sep = "", collapse = "")
        data_file <- paste0("temp/data",i,basename(file),".json")
        out_file <- paste0("temp/mcmc", i,basename(file),".csv")
        cat("{\n\"D\" : ", DT, ",\n\"y\" : [", paste0(y, collapse = ","),"],\n\"n\" : [", paste0(n, collapse = ","),"],\n\"d\" : [", paste0(d, collapse = ","),"]\n}", file = data_file, sep = "")
  
        system(command = paste0(ifelse(.Platform$OS == "windows", "stan_files\\crm_power.exe", "stan_files/crm_power.out"), " method=sample num_samples=5000 num_warmup=5000 output file=", out_file, " refresh=0 data file=", data_file), ignore.stdout = TRUE)
        par_samps <- read.csv(out_file, comment.char = "#")$theta
      
        p_plug <- d^exp(mean(par_samps))
        p_samps <- sapply(d, \(di) di^exp(par_samps))
        p_post <- colMeans(p_samps)
      }
      p_plug[miss] <- NaN
      p_post[miss] <- NaN
      row["mtd_crmpplug"] <- lad(p_plug)
      row[paste0("pe_crmpplug_",1:DT)] <- p_plug
      
      row["mtd_crmppost"] <- lad(p_post)
      row[paste0("pe_crmppost_",1:DT)] <- p_post
      
      row[paste0("ci_crmpquant_l_",1:DT)] <- sapply(1:DT, \(i)quantile(p_samps[,i], probs = 0.05))
      row[paste0("ci_crmpquant_u_",1:DT)] <- sapply(1:DT, \(i)quantile(p_samps[,i], probs = 0.95))
      if(any(n==0)) row[paste0("ci_crmpquant_l_",miss)] <- NaN
      if(any(n==0)) row[paste0("ci_crmpquant_u_",miss)] <- NaN
      crm_hpd <- sapply(1:DT, \(i) hpd(p_samps[,i], conf = 0.9))
      crm_hpd[,miss] <- NaN
      row[paste0("ci_crmphpd_l_",1:DT)] <- crm_hpd["lower",]
      row[paste0("ci_crmphpd_u_",1:DT)] <- crm_hpd["upper",]
     
      file.remove(data_file)
      file.remove(out_file)
      row
    }
    stopCluster(cl)
    write.table(PartialStat_data, 
                paste0("output/PartialStats/", basename(file)), 
                row.names = FALSE, 
                append = block[1] > 1, 
                col.names =  block[1] == 1, 
                sep = ",", 
                quote = FALSE)
  }
}
closeAllConnections()
  
