set.seed(151)

library(doParallel)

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

normalize <- function(x, exclude = NULL){
  if(!is.null(exclude)) x[exclude] <- NA
  x <- as.numeric(x)
  return(x/sum(x, na.rm = TRUE))
}

runif_buffer <- function(min, max, min_buffer, max_buffer){
  if(min < min_buffer & max > max_buffer){
    l_prop <- runif(n = 1, min = min, max = min_buffer)
    u_prop <- runif(n = 1, min = max_buffer, max = max)
    out <- sample(c(l_prop, u_prop), size = 1, prob = c(min_buffer - min, max - max_buffer))
  } else if(min < min_buffer){
    out <- runif(n = 1, min = min, max = min(max, min_buffer))
  } else {
    out <- runif(n = 1, min = max(min, max_buffer), max = max)
  }
  return(out)
}

quasi_uniform_sim <- function(D1, D2 = 1, phi = 0.3, samples = 1000){
  out <- list()
  for(iter in 1:samples){
    if(iter %% 100 == 0) print(iter)
    ps <- numeric(D1*D2)
    mtd <- (iter %% (D1*D2)) + 1
    mtd1 <- ((mtd-1) %% D1) + 1
    mtd2 <- ((mtd-1) %/% D1) + 1
    B <- phi + (1 - phi)*rbeta(1, shape1 = max(c(D1 + D2 - mtd1 - mtd2, 0.5)), shape2 = 1)
    reps <- 0
    repeat {
      path_ps <- sort(runif(n = D1 + D2 - 1, min = 0, max = B))
      if(lad(path_ps) == (mtd1 + mtd2 - 1) && path_ps[1] <= phi + 0.1) break
      if((reps <- reps + 1) > 100000){
        print("!")
        B <- phi + (1 - phi)*rbeta(1, shape1 = max(c(D1 + D2 - mtd1 - mtd2, 0.5)), shape2 = 1)
        reps <- 0
      }
    }
    path_before_mtd <- c(rep(1,mtd1 - 1), rep(D1,mtd2 - 1))
    if(length(path_before_mtd) > 1) path_before_mtd <- sample(path_before_mtd)
    path_after_mtd <- c(rep(1,D1 - mtd1), rep(D1,D2 - mtd2))
    if(length(path_after_mtd) > 1) path_after_mtd <- sample(path_after_mtd)
    path <- c(path_before_mtd, path_after_mtd)
    path_inds <- cumsum(c(1,path))
    ps[path_inds] <- path_ps
    mtd_p <- ps[mtd]
    
    if(D2 > 1){
      for(row in (D2-1):1){
        max_path <- max(path_inds[(path_inds-1) %/% D1 == row - 1])
        if(max_path == row*D1) next
        for(ind in (max_path + 1):(row*D1)){
          ps[ind] <- runif_buffer(min = ps[ind-1], max = ps[ind + D1], min_buffer = phi - abs(phi - mtd_p), max_buffer = phi + abs(phi - mtd_p))
        }
      }
      
      for(row in 2:D2){
        min_path <- min(path_inds[(path_inds-1) %/% D1 == row - 1])
        if(min_path == (row*D1 - D1 + 1)) next
        for(ind in (min_path - 1):(row*D1 - D1 + 1)){
          ps[ind] <- runif_buffer(min = ps[ind-D1], max = ps[ind + 1], min_buffer = phi - abs(phi - mtd_p), max_buffer = phi + abs(phi - mtd_p))
        }
      }
    }
    out[[iter]] <- ps
  }
  return(out)
}

mtd_algs <- c("mtd_lpt", "mtd_lrpt", "mtd_ipt", "mtd_irpt", "mtd_bclad", "mtd_bciso", "mtd_cir", "mtd_crmpplug", "mtd_crmppost")
pe_algs <- c("pe_obs", "pe_iso", "pe_bcobs", "pe_bciso", "pe_cir", "pe_crmpplug", "pe_crmppost")
ci_algs <- c("ci_beta", "ci_morris", "ci_cir", "ci_crmpquant", "ci_crmphpd")

samples <- 9000
all_dlt_rates <- list()
all_dlt_rates[["4-1"]] <- quasi_uniform_sim(D1 = 4, D2 = 1, samples = samples)
all_dlt_rates[["5-1"]] <- quasi_uniform_sim(D1 = 5, D2 = 1, samples = samples)
all_dlt_rates[["6-1"]] <- quasi_uniform_sim(D1 = 6, D2 = 1, samples = samples)
all_dlt_rates[["4-3"]] <- quasi_uniform_sim(D1 = 4, D2 = 3, samples = samples)
all_dlt_rates[["5-3"]] <- quasi_uniform_sim(D1 = 5, D2 = 3, samples = samples)
all_dlt_rates[["6-2"]] <- quasi_uniform_sim(D1 = 6, D2 = 2, samples = samples)

sqrt(sapply(all_dlt_rates, \(y) mean(sapply(y, \(x) x[lad(x)]-0.3)^2)))

mtd_output <- c()
pe_output <- c()
ci_output <- c()


cpus <- as.numeric(Sys.getenv("SLURM_CPUS_PER_TASK")) - 5
cl <- makeCluster(ifelse(is.na(cpus), 10, cpus), outfile="temp/a_parallel.txt") 
registerDoParallel(cl)
clusterEvalQ(cl, setwd("~/Dissertation/MTD-Selection"))
if(.Platform$OS.type == "windows") clusterEvalQ(cl, .libPaths("C:/Users/Work/AppData/Local/R/win-library/4.2"))
clusterExport(cl, c("mtd_algs", "pe_algs", "ci_algs"))
  
files <- list.files(path = "output/PartialStats/", full.names = TRUE)
max_DT <- 15

for(file in files){
  print(file)
  data <- read.csv(file)
  D1 <- as.numeric(strsplit(split = "_d|_n|-", file)[[1]][2])
  D2 <- as.numeric(strsplit(split = "_d|_n|-", file)[[1]][3])
  DT <- D1*D2
  y <- as.matrix(data[,paste0("y", 1:DT)])
  n <- as.matrix(data[,paste0("n", 1:DT)])
  mult <- data[,"mult"]
  n_samps <- length(all_dlt_rates[[paste0(D1, "-", D2)]])
  clusterExport(cl, c("D1", "D2", "DT", "max_DT", "y", "n", "mult", "lad", "n_samps", "data"))
  
  mtd_results <- foreach(dlt_rates = all_dlt_rates[[paste0(D1, "-", D2)]], .inorder = FALSE, .combine = `+`) %dopar% {
    out <- matrix(0, nrow = length(mtd_algs), ncol = 2*(max_DT+1))
    colnames(out) <- c("pcs", "mse", paste0("pcs_",1:max_DT), paste0("mse_",1:max_DT))
    rownames(out) <- mtd_algs
    mtd <- lad(dlt_rates)
    prob <- normalize(exp(y%*%log(dlt_rates) + (n-y)%*%log(1-dlt_rates))*mult)
    for(alg in mtd_algs){
      mtd_est <- data[[alg]]
      out[alg, "pcs"] <- sum((mtd_est == mtd) * prob)/n_samps
      out[alg, "mse"] <- sum((dlt_rates[mtd_est] - 0.3)^2 * prob)/n_samps
      out[alg, paste0("pcs_", mtd)] <- sum((mtd_est == mtd)*prob)/(n_samps/DT)
      out[alg, paste0("mse_", mtd)] <- sum((dlt_rates[mtd_est] - 0.3)^2*prob)/(n_samps/DT)
    }
    out
  }
  
  pe_results <- foreach(dlt_rates = all_dlt_rates[[paste0(D1, "-", D2)]], .inorder = FALSE, .combine = `+`) %dopar% {
    out <- matrix(0, nrow = length(pe_algs), ncol = 2*(max_DT+1) + 4)
    colnames(out) <- c("mse", "bias", paste0("mse_",1:max_DT), paste0("bias_",1:max_DT), "bias_under", "bias_mtd", "bias_over", "bias_adjacent")
    rownames(out) <- pe_algs
    mtd <- lad(dlt_rates)
    over_mtd <-  (((1:DT - 1) %% D1) >= ((mtd-1) %% D1)) & ((1:DT - 1) %/% D1) >= ((mtd-1) %/% D1)
    under_mtd <- (((1:DT - 1) %% D1) <= ((mtd-1) %% D1)) & ((1:DT - 1) %/% D1) <= ((mtd-1) %/% D1)
    adjacent_mtd <- ! (over_mtd | under_mtd)
    under_mtd[mtd] <- FALSE
    over_mtd[mtd] <- FALSE
    prob <- normalize(exp(y%*%log(dlt_rates) + (n-y)%*%log(1-dlt_rates))*mult)
    prob_d <- list()
    for(d in 1:DT) prob_d[[d]] <- normalize(exp(y%*%log(dlt_rates) + (n-y)%*%log(1-dlt_rates))*mult, exclude = n[,d] == 0)
    if(mtd < DT) prob_bias_over <- prob/sum(prob[rowSums(as.matrix(n[,over_mtd])) > 0])
    if(any(adjacent_mtd)) prob_bias_adjacent <- prob/sum(prob[rowSums(as.matrix(n[,adjacent_mtd])) > 0])
    
    for(alg in pe_algs){
      if(D2 > 1 & alg == "pe_cir") next
      errors <- data[, paste0(alg,"_",1:DT)]
      for(j in 1:DT) errors[,j] <- errors[,j] - dlt_rates[j]
      out[alg, "mse"] <- sum(rowMeans(errors^2, na.rm = TRUE) * prob)/n_samps
      out[alg, "bias"] <- sum(rowMeans(errors, na.rm = TRUE) * prob)/n_samps
      for(d in 1:DT) out[alg, paste0("mse_",d)] <- sum(errors[,d]^2 * prob_d[[d]], na.rm = TRUE)/n_samps
      for(d in 1:DT) out[alg, paste0("bias_",d)] <- sum(errors[,d] * prob_d[[d]], na.rm = TRUE)/n_samps
      
      if(mtd > 1) out[alg, "bias_under"] <- sum(rowMeans(as.matrix(errors[,under_mtd]), na.rm = TRUE) * prob)/(n_samps*(DT-1)/DT)
      out[alg, "bias_mtd"] <- sum(errors[,mtd] * prob, na.rm = TRUE)/n_samps
      if(mtd < DT) out[alg, "bias_over"] <- sum(rowMeans(as.matrix(errors[,over_mtd]), na.rm = TRUE) * prob_bias_over, na.rm = TRUE)/(n_samps*(DT-1)/DT)
      if(any(adjacent_mtd)) out[alg, "bias_adjacent"] <- sum(rowMeans(as.matrix(errors[,adjacent_mtd]), na.rm = TRUE) * prob_bias_adjacent, na.rm = TRUE)/(n_samps*(DT-2)/DT)
    }
    out
  }
  
  ci_results <- foreach(dlt_rates = all_dlt_rates[[paste0(D1, "-", D2)]], .inorder = FALSE, .combine = `+`) %dopar% {
    out <- matrix(0, nrow = length(ci_algs), ncol = 2*(max_DT+1))
    colnames(out) <- c("coverage", "avg_length", paste0("coverage_",1:max_DT), paste0("avg_length_",1:max_DT))
    rownames(out) <- ci_algs
    prob <- normalize(exp(y%*%log(dlt_rates) + (n-y)%*%log(1-dlt_rates))*mult)
    prob_d <- list()
    for(d in 1:DT) prob_d[[d]] <- normalize(exp(y%*%log(dlt_rates) + (n-y)%*%log(1-dlt_rates))*mult, exclude = n[,d] == 0)
    
    for(alg in ci_algs){
      covers <- lens <- matrix(nrow = nrow(data), ncol = DT)
      for(j in 1:DT) covers[,j] <- data[,paste0(alg,"_l_",j)] < dlt_rates[j] & data[,paste0(alg,"_u_",j)] > dlt_rates[j]
      lens <- data[,paste0(alg,"_u_",1:DT)] - data[,paste0(alg,"_l_",1:DT)]
      out[alg,"coverage"] <- sum(rowMeans(covers, na.rm = TRUE) * prob, na.rm = TRUE)/n_samps
      out[alg,"avg_length"] <- sum(rowMeans(lens, na.rm = TRUE) * prob, na.rm = TRUE)/n_samps
      for(d in 1:DT) out[alg, paste0("coverage_",d)] <- sum(covers[,d] * prob_d[[d]], na.rm = TRUE)/n_samps
      for(d in 1:DT) out[alg, paste0("avg_length_",d)] <- sum(lens[,d] * prob_d[[d]], na.rm = TRUE)/n_samps
    }
    out
  }

  apnd <- file != files[1]
  write.table(data.frame(method = rownames(mtd_results), file = basename(file), mtd_results), 
              file = "output/Results/MTD_Results.csv", 
              append = apnd, col.names = !apnd, sep = ",", na = "", quote = FALSE, row.names = FALSE)
  write.table(data.frame(method = rownames(pe_results), file = basename(file), pe_results), 
              file = "output/Results/PointEstimate_Results.csv", 
              append = apnd, col.names = !apnd, sep = ",", na = "", quote = FALSE, row.names = FALSE)
  write.table(data.frame(method = rownames(ci_results), file = basename(file), ci_results), 
              file = "output/Results/CredibleIntervals_Results.csv", 
              append = apnd, col.names = !apnd, sep = ",", na = "", quote = FALSE, row.names = FALSE)
}

stopCluster(cl)

if(FALSE){
  library(ggplot2)
  sub_samps <- 20
  p_vec <- c()
  for(scenario in names(all_dlt_rates)){
     p <- all_dlt_rates[[scenario]][sample(1:samples, size = sub_samps)]
     names(p) <- paste0(scenario, "_samp_", sprintf(1:sub_samps, fmt = "%02i"),"_d_")
     p_vec <- c(p_vec, unlist(p))
  }
  plot_data <- data.frame(scenario = factor(substr(names(p_vec), 1, 3), 
                                            levels = c("4-1", "4-3", "5-1", "5-3", "6-1", "6-2"),
                                            labels = c("J=4", "J=4, K=3", "J=5", "J=5, K=3", "J=6", "J=6, K=2")),
                          sampl = as.factor(substr(names(p_vec), 10, 11)),
                          p = p_vec)
  
  d1 <- as.numeric(substr(names(p_vec), 1, 1))
  d2 <- as.numeric(substr(names(p_vec), 3, 3))
  ind <- as.numeric(substr(names(p_vec), 15, 16))
  plot_data$d <- ifelse(d2 == 1, ind, paste0("(", ((ind-1) %% d1)+1, ",", ((ind-1) %/% d1) + 1, ")"))
  plot_data$d <- factor(plot_data$d, levels = c(1:6, paste0("(", rep(1:6, 3), ",", rep(1:3, each = 6),")")))
  
  curves_fig <- ggplot(data = plot_data, mapping = aes(x = d, y = p, color = sampl, group = sampl)) + 
    geom_line() +
    labs(y = "Toxicity rate", x = "Dose level") + 
    facet_wrap(facets = vars(scenario), ncol = 2, scales = "free_x")+
    scale_color_discrete(guide="none")+theme_minimal()
  ggsave(plot = curves_fig, 
         device = "png", 
         filename = "output/Figures/curves_fig.png", 
         width = 1400, height = 800, units = "px", 
         scale = 2)
}
