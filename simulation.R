# Section 4 Simulation study

# Load Package
library(survival)
library(mvtnorm)
library(dplyr)
library(foreach)
library(doParallel)
library(doSNOW)
library(dplyr)
library(tidyr)

# Simulation setting (variation)
sim_title <- list(
  # S1.1, S2.1, S13.1, S14.1, S25.1
  list(type = "Poc", alp_SF = function(t) alp*log(1 + (exp(1) - 1)*t), HR_pla = 0.7, lambda = 1, S_num = c(1.1, 2.1, 13.1, 14.1, 25.1)),
  # S1.2, S2.2, S13.2, S14.2, S25.2
  list(type = "Obf", alp_SF = function(t) 2*(1 - pnorm(qnorm(1 - alp/2)/sqrt(t))), HR_pla = 0.7, lambda = 1, S_num = c(1.2, 2.2, 13.2, 14.2, 25.2)),
  # S3.1, S4.1, S15.1, S16.1, S26.1
  list(type = "Poc", alp_SF = function(t) alp*log(1 + (exp(1) - 1)*t), HR_pla = 0.8, lambda = 1, S_num = c(3.1, 4.1, 15.1, 16.1, 26.1)),
  # S3.2, S4.2, S15.2, S16.2, S26.2
  list(type = "Obf", alp_SF = function(t) 2*(1 - pnorm(qnorm(1 - alp/2)/sqrt(t))), HR_pla = 0.8, lambda = 1, S_num = c(3.2, 4.2, 15.2, 16.2, 26.2)),
  # S5.1, S6.1, S17.1, S18.1, S27.1
  list(type = "Poc", alp_SF = function(t) alp*log(1 + (exp(1) - 1)*t), HR_pla = 0.7, lambda = 0.5, S_num = c(5.1, 6.1, 17.1, 18.1, 27.1)),
  # S5.2, S6.2, S17.2, S18.2, S27.2
  list(type = "Obf", alp_SF = function(t) 2*(1 - pnorm(qnorm(1 - alp/2)/sqrt(t))), HR_pla = 0.7, lambda = 0.5, S_num = c(5.2, 6.2, 17.2, 18.2, 27.2)),
  # S7.1, S8.1, S19.1, S20.1, S28.1
  list(type = "Poc", alp_SF = function(t) alp*log(1 + (exp(1) - 1)*t), HR_pla = 0.8, lambda = 0.5, S_num = c(7.1, 8.1, 19.1, 20.1, 28.1)),
  # S7.2, S8.2, S19.2, S20.2, S28.2
  list(type = "Obf", alp_SF = function(t) 2*(1 - pnorm(qnorm(1 - alp/2)/sqrt(t))), HR_pla = 0.8, lambda = 0.5, S_num = c(7.2, 8.2, 19.2, 20.2, 28.2)),
  # S9.1, S10.1, S21.1, S22.1, S29.1
  list(type = "Poc", alp_SF = function(t) alp*log(1 + (exp(1) - 1)*t), HR_pla = 0.7, lambda = 2, S_num = c(9.1, 10.1, 21.1, 22.1, 29.1)),
  # S9.2, S10.2, S21.2, S22.2, S29.2
  list(type = "Obf", alp_SF = function(t) 2*(1 - pnorm(qnorm(1 - alp/2)/sqrt(t))), HR_pla = 0.7, lambda = 2, S_num = c(9.2, 10.2, 21.2, 22.2, 29.2)),
  # S11.1, S12.1, S23.1, S24.1, S30.1
  list(type = "Poc", alp_SF = function(t) alp*log(1 + (exp(1) - 1)*t), HR_pla = 0.8, lambda = 2, S_num = c(11.1, 12.1, 23.1, 24.1, 30.1)),
  # S11.2, S12.2, S23.2, S24.2, S30.2
  list(type = "Obf", alp_SF = function(t) 2*(1 - pnorm(qnorm(1 - alp/2)/sqrt(t))), HR_pla = 0.8, lambda = 2, S_num = c(11.2, 12.2, 23.2, 24.2, 30.2))
)

sim_sets <- list(
  # Pocock
  "Poc" = list(
    # HR_pla = 0.7
    "0.7" = list(
      list(IT = 0.35, N_all = 516, N_eve = 273),
      list(IT = 0.5, N_all = 524, N_eve = 277),
      list(IT = 0.7, N_all = 522, N_eve = 276)
    ),
    #  HR_pla = 0.8
    "0.8" = list(
      list(IT = 0.35, N_all = 1262, N_eve = 696),
      list(IT = 0.5, N_all = 1284, N_eve = 708),
      list(IT = 0.7, N_all = 1280, N_eve = 706)
    )
  ),
  # O'Brien-Fleming
  "Obf" = list(
    # HR_pla = 0.7
    "0.7" = list(
      list(IT = 0.35, N_all = 468, N_eve = 247),
      list(IT = 0.5, N_all = 468, N_eve = 248),
      list(IT = 0.7, N_all = 474, N_eve = 251)
    ),
    # HR_pla = 0.8
    "0.8" = list(
      list(IT = 0.35, N_all = 1144, N_eve = 631),
      list(IT = 0.5, N_all = 1148, N_eve = 633),
      list(IT = 0.7, N_all = 1160, N_eve = 640)
    )
  )
)

HRs <- seq(0.5, 0.85, by = 0.05)

# List for results
results <- list()
All_sum_rank_CMAE <- list()
All_sum_cat_CMAE <- list()
All_sum_rank_WCMAE <- list()
All_sum_cat_WCMAE <- list()

for(g in seq_along(sim_title)){
  title <- sim_title[[g]]
  sim_title_key <- paste0("S", paste(title$S_num, collapse = "_"))
  
  # Sub list for results
  results[[sim_title_key]] <- list()
  
  type <- title$type
  alp_SF <- title$alp_SF
  HR_pla <- title$HR_pla
  lambda <- title$lambda
  HR_pla_key <- as.character(title$HR_pla)
  lambda_key <- as.character(title$lambda)
  
  sim_title_sets <- sim_sets[[type]][[HR_pla_key]]
  
  for(sim in sim_title_sets){
    IT <- sim$IT
    N_all <- sim$N_all
    N_eve <- sim$N_eve
    IT_key <- as.character(sim$IT)
    
    for(HR in HRs){
      HR_key <- as.character(HR)
      
      # Simulation setting (fixed)
      alp <- 0.025
      nl_HR_pla <- -log(HR_pla)
      per_reg <- 3
      nl_HR <- -log(HR)
      N_eve_IA <- ceiling(N_eve*IT) 
      IT_act <- N_eve_IA/N_eve
      bou_IA <- qnorm(1 - alp_SF(IT_act))
      alp_IA <- (1 - pnorm(bou_IA)) 
      
      # Core setting
      N_sim <- 5000
      facs <- which(N_sim %% seq_len(N_sim) == 0)
      N_core <- max(facs[facs <= detectCores()])
      clus <- makeCluster(N_core)
      N_sim_each <- N_sim/N_core 
      
      # Simulation
      All <- foreach(h = 1:N_core, .combine = rbind) %dopar% {
        library(survival)
        out <- NULL
        N_boot <- 1000
        N_re <- 25
        
        i <- 0
        
        for(i in 1:N_sim_each){
          set.seed(123*h + 456*i)
          
          # Lists for CIs
          nl_HR_CMAE_1000 <- numeric(N_boot)
          t_asts_CMAE <- numeric(N_boot)
          nl_HR_WCMAE_1000 <- numeric(N_boot)
          t_asts_WCMAE <- numeric(N_boot)
          
          j <- 0
          
          while(j < 1){
            # Generate datasets
            group <- rep(c(0, 1), each = N_all/2)
            G <- ifelse(group == 1, 1, 0)
            theta <- nl_HR
            t_reg <- runif(N_all, min = 0, max = per_reg)
            t_surv <- t_reg + rweibull(N_all, shape = lambda, scale = exp((theta*G)/lambda))
            dat <- data.frame(group, t_reg, t_surv)
            sort_dat <- dat[order(dat$t_surv), ]
            t_crit_IA <- sort_dat$t_surv[N_eve_IA]
            dat_IA <- subset(sort_dat, t_reg <= t_crit_IA)
            stat_IA <- ifelse(dat_IA$t_surv <= t_crit_IA, TRUE, FALSE)
            dat_IA$stat_IA <- stat_IA
            dat_IA$t_surv_IA <- ifelse(stat_IA, dat_IA$t_surv - dat_IA$t_reg, t_crit_IA - dat_IA$t_reg)
            
            # Cox regression
            Cox_IA <- coxph(Surv(t_surv_IA, stat_IA) ~ group, data = dat_IA)
            coef_IA <- summary(Cox_IA)$coefficients
            nl_HR_MLE_IA <- - coef_IA[1]
            
            # Early termination for efficacy
            if(coef_IA[5] <= alp_IA & coef_IA[4] <= - bou_IA){
              j <- j + 1
              
              con_bias_MLE_IA <- nl_HR_MLE_IA - nl_HR
              
              bias_MLE_IA <- coef_IA[3]*(dnorm((nl_HR_MLE_IA - bou_IA*coef_IA[3])/coef_IA[3])/pnorm((nl_HR_MLE_IA - bou_IA*coef_IA[3])/coef_IA[3]))
              nl_HR_CMAE_IA <- nl_HR_MLE_IA - bias_MLE_IA
              con_bias_CMAE_IA <- nl_HR_CMAE_IA - nl_HR
              
              c_hat_IA <- (nl_HR_MLE_IA - nl_HR_pla)^2/((nl_HR_MLE_IA - nl_HR_pla)^2 + coef_IA[3]^2)
              theta_ast_IA <- c_hat_IA*nl_HR_MLE_IA + (1 - c_hat_IA)*nl_HR_pla
              bias_theta_ast_IA <- coef_IA[3]*(dnorm((theta_ast_IA - bou_IA*coef_IA[3])/coef_IA[3])/pnorm((theta_ast_IA - bou_IA*coef_IA[3])/coef_IA[3]))
              nl_HR_WCMAE_IA <- nl_HR_MLE_IA - bias_theta_ast_IA
              con_bias_WCMAE_IA <- nl_HR_WCMAE_IA - nl_HR
              
              # Bootstrap for CIs
              for(k in 1:N_boot){
                N_row <- nrow(dat_IA)
                re_ind <- sample(1:N_row, N_row, replace = TRUE)
                re_dat <- dat_IA[re_ind, ]
                
                Cox_boot <- coxph(Surv(t_surv_IA, stat_IA) ~ group, data = re_dat)
                coef_boot <- summary(Cox_boot)$coefficients
                nl_HR_MLE_boot <- - coef_boot[1]
                
                bias_MLE_boot <- coef_boot[3]*(dnorm((nl_HR_MLE_boot - bou_IA*coef_boot[3])/coef_boot[3])/pnorm((nl_HR_MLE_boot - bou_IA*coef_boot[3])/coef_boot[3]))
                nl_HR_CMAE_boot <- nl_HR_MLE_boot - bias_MLE_boot
                nl_HR_CMAE_1000[k] <- nl_HR_CMAE_boot
                
                c_hat_boot <- (nl_HR_MLE_boot - nl_HR_pla)^2/((nl_HR_MLE_boot - nl_HR_pla)^2 + coef_boot[3]^2)
                theta_ast_boot <- c_hat_boot*nl_HR_MLE_boot + (1 - c_hat_boot)*nl_HR_pla
                bias_theta_ast_boot <- coef_boot[3]*(dnorm((theta_ast_boot - bou_IA*coef_boot[3])/coef_boot[3])/pnorm((theta_ast_boot - bou_IA*coef_boot[3])/coef_boot[3]))
                nl_HR_WCMAE_boot <- nl_HR_MLE_boot - bias_theta_ast_boot
                nl_HR_WCMAE_1000[k] <- nl_HR_WCMAE_boot
                
                # B-t method
                nl_HR_CMAE_re <- numeric(N_re) 
                diff_CMAE <- numeric(N_re) 
                nl_HR_WCMAE_re <- numeric(N_re)
                diff_WCMAE <- numeric(N_re)
                
                for(l in 1:N_re){
                  re_re_ind <- sample(1:N_row, N_row, replace = TRUE) 
                  re_re_dat <- re_dat[re_re_ind, ]
                  
                  Cox_re_boot <- coxph(Surv(t_surv_IA, stat_IA) ~ group, data = re_re_dat)
                  coef_re_boot <- summary(Cox_re_boot)$coefficients
                  nl_HR_MLE_re_boot <- - coef_re_boot[1]
                  
                  bias_MLE_re_boot <- coef_re_boot[3]*(dnorm((nl_HR_MLE_re_boot - bou_IA*coef_re_boot[3])/coef_re_boot[3])/pnorm((nl_HR_MLE_re_boot - bou_IA*coef_re_boot[3])/coef_re_boot[3]))
                  nl_HR_CMAE_re_boot <- nl_HR_MLE_re_boot - bias_MLE_re_boot
                  nl_HR_CMAE_re[l] <- nl_HR_CMAE_re_boot
                  
                  c_hat_re_boot <- (nl_HR_MLE_re_boot - nl_HR_pla)^2/((nl_HR_MLE_re_boot - nl_HR_pla)^2 + coef_re_boot[3]^2)
                  theta_ast_re_boot <- c_hat_re_boot*nl_HR_MLE_re_boot + (1 - c_hat_re_boot)*nl_HR_pla
                  bias_theta_ast_re_boot <- coef_re_boot[3]*(dnorm((theta_ast_re_boot - bou_IA*coef_re_boot[3])/coef_re_boot[3])/pnorm((theta_ast_re_boot - bou_IA*coef_re_boot[3])/coef_re_boot[3]))
                  nl_HR_WCMAE_re_boot <- nl_HR_MLE_re_boot - bias_theta_ast_re_boot
                  nl_HR_WCMAE_re[l] <- nl_HR_WCMAE_re_boot
                }
                
                theta_ast2_dot_CMAE <- sum(nl_HR_CMAE_re)/N_re 
                theta_ast2_dot_WCMAE <- sum(nl_HR_WCMAE_re)/N_re 
                
                for(l in 1:N_re){
                  diff_CMAE[l] <- theta_ast2_dot_CMAE - nl_HR_CMAE_re[l]
                  diff_WCMAE[l] <- theta_ast2_dot_WCMAE - nl_HR_WCMAE_re[l]
                }
                
                se_CMAE <- (sum(diff_CMAE^2)/(N_re - 1))^(1/2) 
                t_ast_CMAE <- (nl_HR_CMAE_boot - nl_HR_CMAE_IA)/se_CMAE
                t_asts_CMAE[k] <- t_ast_CMAE
                se_WCMAE <- (sum(diff_WCMAE^2)/(N_re - 1))^(1/2) 
                t_ast_WCMAE <- (nl_HR_WCMAE_boot - nl_HR_WCMAE_IA)/se_WCMAE
                t_asts_WCMAE[k] <- t_ast_WCMAE
              }
              
              # PCT method
              per_CMAE <- quantile(nl_HR_CMAE_1000, c(0.025, 0.975)) 
              l_p_CMAE <- per_CMAE[1]
              u_p_CMAE <- per_CMAE[2]
              wid_p_CMAE <- u_p_CMAE - l_p_CMAE
              per_WCMAE <- quantile(nl_HR_WCMAE_1000, c(0.025, 0.975)) 
              l_p_WCMAE <- per_WCMAE[1]
              u_p_WCMAE <- per_WCMAE[2]
              wid_p_WCMAE <- u_p_WCMAE - l_p_WCMAE
              
              # BCa method
              loo_CMAE <- numeric(N_row) 
              top_CMAE <- numeric(N_row) 
              loo_WCMAE <- numeric(N_row) 
              top_WCMAE <- numeric(N_row) 
              
              for(m in 1:N_row){
                mth_dat <- dat_IA[-m, ]
                
                mth_Cox <- coxph(Surv(t_surv_IA, stat_IA) ~ group, data = mth_dat)
                mth_coef <- summary(mth_Cox)$coefficients
                mth_nl_HR_MLE <- - mth_coef[1]
                
                mth_bias_MLE <- mth_coef[3]*(dnorm((mth_nl_HR_MLE - bou_IA*mth_coef[3])/mth_coef[3])/pnorm((mth_nl_HR_MLE - bou_IA*mth_coef[3])/mth_coef[3]))
                mth_nl_HR_CMAE <- mth_nl_HR_MLE - mth_bias_MLE
                loo_CMAE[m] <- mth_nl_HR_CMAE
                
                mth_c_hat <- (mth_nl_HR_MLE - nl_HR_pla)^2/((mth_nl_HR_MLE - nl_HR_pla)^2 + mth_coef[3]^2)
                mth_theta_ast <- mth_c_hat*mth_nl_HR_MLE + (1 - mth_c_hat)*nl_HR_pla
                mth_bias_theta_ast <-  mth_coef[3]*(dnorm((mth_theta_ast - bou_IA*mth_coef[3])/mth_coef[3])/pnorm((mth_theta_ast - bou_IA*mth_coef[3])/mth_coef[3]))
                mth_nl_HR_WCMAE <- mth_nl_HR_MLE - mth_bias_theta_ast
                loo_WCMAE[m] <- mth_nl_HR_WCMAE
              }
              
              theta_dot_CMAE <- sum(loo_CMAE)/N_row
              theta_dot_WCMAE <- sum(loo_WCMAE)/N_row
              
              for(m in 1:N_row){
                top_CMAE[m] <- theta_dot_CMAE - loo_CMAE[m]
                top_WCMAE[m] <- theta_dot_WCMAE - loo_WCMAE[m]
              }
              
              acc_CMAE <- (sum(top_CMAE^3))/(6*(sum(top_CMAE^2))^(3/2))
              prop_CMAE <- sum(nl_HR_CMAE_1000 < nl_HR_CMAE_IA)/N_boot
              z0_CMAE <- qnorm(prop_CMAE)
              acc_WCMAE <- (sum(top_WCMAE^3))/(6*(sum(top_WCMAE^2))^(3/2))
              prop_WCMAE <- sum(nl_HR_WCMAE_1000 < nl_HR_WCMAE_IA)/N_boot
              z0_WCMAE <- qnorm(prop_WCMAE)
              
              alp1_CMAE <- pnorm(z0_CMAE + (z0_CMAE + qnorm(0.025))/(1 - acc_CMAE*(z0_CMAE + qnorm(0.025)))) 
              alp2_CMAE <- pnorm(z0_CMAE + (z0_CMAE + qnorm(0.975))/(1 - acc_CMAE*(z0_CMAE + qnorm(0.975)))) 
              bca_q_CMAE <- quantile(nl_HR_CMAE_1000, c(alp1_CMAE, alp2_CMAE))
              l_bca_CMAE <- bca_q_CMAE[1]
              u_bca_CMAE <- bca_q_CMAE[2]
              wid_bca_CMAE <- u_bca_CMAE - l_bca_CMAE
              alp1_WCMAE <- pnorm(z0_WCMAE + (z0_WCMAE + qnorm(0.025))/(1 - acc_WCMAE*(z0_WCMAE + qnorm(0.025)))) 
              alp2_WCMAE <- pnorm(z0_WCMAE + (z0_WCMAE + qnorm(0.975))/(1 - acc_WCMAE*(z0_WCMAE + qnorm(0.975)))) 
              bca_q_WCMAE <- quantile(nl_HR_WCMAE_1000, c(alp1_WCMAE, alp2_WCMAE))
              l_bca_WCMAE <- bca_q_WCMAE[1]
              u_bca_WCMAE <- bca_q_WCMAE[2]
              wid_bca_WCMAE <- u_bca_WCMAE - l_bca_WCMAE
              
              # RPCT method
              l_rp_CMAE <- 2*nl_HR_CMAE_IA - per_CMAE[2]
              u_rp_CMAE <- 2*nl_HR_CMAE_IA - per_CMAE[1]
              wid_rp_CMAE <- u_rp_CMAE - l_rp_CMAE
              l_rp_WCMAE <- 2*nl_HR_WCMAE_IA - per_WCMAE[2]
              u_rp_WCMAE <- 2*nl_HR_WCMAE_IA - per_WCMAE[1]
              wid_rp_WCMAE <- u_rp_WCMAE - l_rp_WCMAE
              
              # B-t method
              sort_t_ast_CMAE <- sort(t_asts_CMAE)
              l_t_CMAE <- nl_HR_CMAE_IA - sort_t_ast_CMAE[0.975*N_boot]*coef_IA[3]
              u_t_CMAE <- nl_HR_CMAE_IA - sort_t_ast_CMAE[0.025*N_boot]*coef_IA[3]
              wid_t_CMAE <- u_t_CMAE - l_t_CMAE
              sort_t_ast_WCMAE <- sort(t_asts_WCMAE)
              l_t_WCMAE <- nl_HR_WCMAE_IA - sort_t_ast_WCMAE[0.975*N_boot]*coef_IA[3]
              u_t_WCMAE <- nl_HR_WCMAE_IA - sort_t_ast_WCMAE[0.025*N_boot]*coef_IA[3]
              wid_t_WCMAE <- u_t_WCMAE - l_t_WCMAE
              
              # NAPP method
              var_CMAE <- var(nl_HR_CMAE_1000) 
              sd_CMAE <- sqrt(var_CMAE)
              l_na_CMAE <- nl_HR_CMAE_IA - qnorm(1 - alp)*sd_CMAE
              u_na_CMAE <- nl_HR_CMAE_IA + qnorm(1 - alp)*sd_CMAE
              wid_na_CMAE <- u_na_CMAE - l_na_CMAE
              var_WCMAE <- var(nl_HR_WCMAE_1000) 
              sd_WCMAE <- sqrt(var_WCMAE)
              l_na_WCMAE <- nl_HR_WCMAE_IA - qnorm(1 - alp)*sd_WCMAE
              u_na_WCMAE <- nl_HR_WCMAE_IA + qnorm(1 - alp)*sd_WCMAE
              wid_na_WCMAE <- u_na_WCMAE - l_na_WCMAE
              
              # Wald 
              l_wal_MLE <- nl_HR_MLE_IA - qnorm(1 - alp)*coef_IA[3]
              u_wal_MLE <- nl_HR_MLE_IA + qnorm(1 - alp)*coef_IA[3]
              wid_wal_MLE <- u_wal_MLE - l_wal_MLE
              
              out <- rbind(out, data.frame(l_p_CMAE = l_p_CMAE, u_p_CMAE = u_p_CMAE,
                                           l_bca_CMAE = l_bca_CMAE, u_bca_CMAE = u_bca_CMAE,
                                           l_rp_CMAE = l_rp_CMAE, u_rp_CMAE = u_rp_CMAE,
                                           l_t_CMAE = l_t_CMAE, u_t_CMAE = u_t_CMAE,
                                           l_na_CMAE = l_na_CMAE, u_na_CMAE = u_na_CMAE,
                                           l_p_WCMAE = l_p_WCMAE, u_p_WCMAE = u_p_WCMAE,
                                           l_bca_WCMAE = l_bca_WCMAE, u_bca_WCMAE = u_bca_WCMAE,
                                           l_rp_WCMAE = l_rp_WCMAE, u_rp_WCMAE = u_rp_WCMAE,
                                           l_t_WCMAE = l_t_WCMAE, u_t_WCMAE = u_t_WCMAE,
                                           l_na_WCMAE = l_na_WCMAE, u_na_WCMAE = u_na_WCMAE,
                                           l_wal_MLE = l_wal_MLE, u_wal_MLE = u_wal_MLE,
                                           wid_p_CMAE = wid_p_CMAE, wid_bca_CMAE = wid_bca_CMAE, wid_rp_CMAE = wid_rp_CMAE, wid_t_CMAE = wid_t_CMAE, wid_na_CMAE = wid_na_CMAE,
                                           wid_p_WCMAE = wid_p_WCMAE, wid_bca_WCMAE = wid_bca_WCMAE, wid_rp_WCMAE = wid_rp_WCMAE, wid_t_WCMAE = wid_t_WCMAE, wid_na_WCMAE = wid_na_WCMAE,
                                           wid_wal_MLE = wid_wal_MLE,
                                           con_bias_MLE = con_bias_MLE_IA, con_bias_CMAE = con_bias_CMAE_IA, con_bias_WCMAE = con_bias_WCMAE_IA))
            } else {
            }
          }
        }
        return(out)
      }
      stopCluster(clus)
      
      # Coverage probability
      CP_p_CMAE <- sum(All$l_p_CMAE <= nl_HR & nl_HR <= All$u_p_CMAE)/N_sim
      CP_bca_CMAE <- sum(All$l_bca_CMAE <= nl_HR & nl_HR <= All$u_bca_CMAE)/N_sim
      CP_rp_CMAE <- sum(All$l_rp_CMAE <= nl_HR & nl_HR <= All$u_rp_CMAE)/N_sim
      CP_t_CMAE <- sum(All$l_t_CMAE <= nl_HR & nl_HR <= All$u_t_CMAE)/N_sim
      CP_na_CMAE <- sum(All$l_na_CMAE <= nl_HR & nl_HR <= All$u_na_CMAE)/N_sim
      CP_p_WCMAE <- sum(All$l_p_WCMAE <= nl_HR & nl_HR <= All$u_p_WCMAE)/N_sim
      CP_bca_WCMAE <- sum(All$l_bca_WCMAE <= nl_HR & nl_HR <= All$u_bca_WCMAE)/N_sim
      CP_rp_WCMAE <- sum(All$l_rp_WCMAE <= nl_HR & nl_HR <= All$u_rp_WCMAE)/N_sim
      CP_t_WCMAE <- sum(All$l_t_WCMAE <= nl_HR & nl_HR <= All$u_t_WCMAE)/N_sim
      CP_na_WCMAE <- sum(All$l_na_WCMAE <= nl_HR & nl_HR <= All$u_na_WCMAE)/N_sim
      CP_wal_MLE <- sum(All$l_wal_MLE <= nl_HR & nl_HR <= All$u_wal_MLE)/N_sim
      
      # Confidence interval width
      mean_wid_p_CMAE <- mean(All$wid_p_CMAE)
      mean_wid_bca_CMAE <- mean(All$wid_bca_CMAE)
      mean_wid_rp_CMAE <- mean(All$wid_rp_CMAE)
      mean_wid_t_CMAE <- mean(All$wid_t_CMAE)
      mean_wid_na_CMAE <- mean(All$wid_na_CMAE)
      mean_wid_p_WCMAE <- mean(All$wid_p_WCMAE)
      mean_wid_bca_WCMAE <- mean(All$wid_bca_WCMAE)
      mean_wid_rp_WCMAE <- mean(All$wid_rp_WCMAE)
      mean_wid_t_WCMAE <- mean(All$wid_t_WCMAE)
      mean_wid_na_WCMAE <- mean(All$wid_na_WCMAE)
      mean_wid_wal_MLE <- mean(All$wid_wal_MLE)
      
      # Conditional bias
      mean_con_bias_CMAE <- mean(All$con_bias_CMAE)
      mean_con_bias_WCMAE <- mean(All$con_bias_WCMAE)
      mean_con_bias_MLE <- mean(All$con_bias_MLE)
      
      # Result
      # Coverage probability
      CP_CMAE <- data.frame(
        PCT = round(CP_p_CMAE*100, 1),
        BCa = round(CP_bca_CMAE*100, 1),
        RPCT = round(CP_rp_CMAE*100, 1),
        B_t = round(CP_t_CMAE*100, 1),
        NAPP = round(CP_na_CMAE*100, 1)
      )
      
      CP_WCMAE <- data.frame(
        PCT = round(CP_p_WCMAE*100, 1),
        BCa = round(CP_bca_WCMAE*100, 1),
        RPCT = round(CP_rp_WCMAE*100, 1),
        B_t = round(CP_t_WCMAE*100, 1),
        NAPP = round(CP_na_WCMAE*100, 1)
      )
      
      CP_MLE <- data.frame(
        Wald = round(CP_wal_MLE*100, 1)
      )
      
      # Confidence interval width
      wid_CMAE <- data.frame(
        PCT = round(mean_wid_p_CMAE, 3),
        BCa = round(mean_wid_bca_CMAE, 3),
        RPCT = round(mean_wid_rp_CMAE, 3),
        B_t = round(mean_wid_t_CMAE, 3),
        NAPP = round(mean_wid_na_CMAE, 3)
      )
      wid_WCMAE <- data.frame(
        PCT = round(mean_wid_p_WCMAE, 3),
        BCa = round(mean_wid_bca_WCMAE, 3),
        RPCT = round(mean_wid_rp_WCMAE, 3),
        B_t = round(mean_wid_t_WCMAE, 3),
        NAPP = round(mean_wid_na_WCMAE, 3)
      )
      wid_MLE <- data.frame(
        Wald = round(mean_wid_wal_MLE, 3)
      )
      
      # Conditional bias
      CB <- data.frame(
        CMAE = round(mean_con_bias_CMAE, 3),
        WCMAE = round(mean_con_bias_WCMAE, 3),
        MLE = round(mean_con_bias_MLE, 3)
      )
      
      # Lists for results
      if(!type %in% names(results[[sim_title_key]])) results[[sim_title_key]][[type]] <- list()
      if(!HR_pla_key %in% names(results[[sim_title_key]][[type]])) results[[sim_title_key]][[type]][[HR_pla_key]] <- list()
      if(!lambda_key %in% names(results[[sim_title_key]][[type]][[HR_pla_key]])) results[[sim_title_key]][[type]][[HR_pla_key]][[lambda_key]] <- list()
      if(!IT_key %in% names(results[[sim_title_key]][[type]][[HR_pla_key]][[lambda_key]])) results[[sim_title_key]][[type]][[HR_pla_key]][[lambda_key]][[IT_key]] <- list()
      if(!HR_key %in% names(results[[sim_title_key]][[type]][[HR_pla_key]][[lambda_key]][[IT_key]])) results[[sim_title_key]][[type]][[HR_pla_key]][[lambda_key]][[IT_key]][[HR_key]] <- list()
      
      # Results
      results[[sim_title_key]][[type]][[HR_pla_key]][[lambda_key]][[IT_key]][[HR_key]] <- list(
        CP_CMAE = CP_CMAE,
        CP_WCMAE = CP_WCMAE,
        CP_MLE = CP_MLE,
        wid_CMAE = wid_CMAE,
        wid_WCMAE = wid_WCMAE,
        wid_MLE = wid_MLE,
        CB = CB
      )
    }
  }
  # Make tables
  S_nums <- as.numeric(unlist(strsplit(gsub("S", "", sim_title_key), "_")))
  sub_res <- results[[sim_title_key]][[type]][[HR_pla_key]][[lambda_key]]
  IT_keys <- names(sub_res)
  HR_keys <- sort(names(sub_res[[1]]), decreasing = TRUE)
  
  # Coverage probability (CMAE)
  df_CP_CMAE <- list()
  for(IT in IT_keys){
    first_row <- TRUE
    for(HR in HR_keys){
      cells <- sub_res[[IT]][[HR]]
      df_CP_CMAE[[length(df_CP_CMAE) + 1]] <- data.frame(
        IT = if(first_row) as.numeric(IT) else "",
        HR = as.numeric(HR),
        PCT = cells$CP_CMAE["PCT"],
        BCa = cells$CP_CMAE["BCa"],
        RPCT = cells$CP_CMAE["RPCT"],
        B_t = cells$CP_CMAE["B_t"],
        NAPP = cells$CP_CMAE["NAPP"],
        Wald = cells$CP_MLE["Wald"]
      )
      first_row <- FALSE
    }
  }
  Table_CP_CMAE <- do.call(rbind, df_CP_CMAE)
  num_row_CP_CMAE <- Table_CP_CMAE$HR != ""
  Table_CP_CMAE[num_row_CP_CMAE, 3:8] <- apply(Table_CP_CMAE[num_row_CP_CMAE, 3:8], 2, function(x){
    sprintf("%.1f", as.numeric(x))
  })
  S_num1 <- S_nums[1] 
  Table_name1 <- paste0("Table_S", S_num1)
  assign(Table_name1, Table_CP_CMAE)
  
  # Coverage probability (WCMAE)
  df_CP_WCMAE <- list()
  for(IT in IT_keys){
    first_row <- TRUE
    for(HR in HR_keys){
      cells <- sub_res[[IT]][[HR]]
      df_CP_WCMAE[[length(df_CP_WCMAE) + 1]] <- data.frame(
        IT = if(first_row) as.numeric(IT) else "",
        HR = as.numeric(HR),
        PCT = cells$CP_WCMAE["PCT"],
        BCa = cells$CP_WCMAE["BCa"],
        RPCT = cells$CP_WCMAE["RPCT"],
        B_t = cells$CP_WCMAE["B_t"],
        NAPP = cells$CP_WCMAE["NAPP"],
        Wald = cells$CP_MLE["Wald"]
      )
      first_row <- FALSE
    }
  }
  Table_CP_WCMAE <- do.call(rbind, df_CP_WCMAE)
  num_row_CP_WCMAE <- Table_CP_WCMAE$HR != ""
  Table_CP_WCMAE[num_row_CP_WCMAE, 3:8] <- apply(Table_CP_WCMAE[num_row_CP_WCMAE, 3:8], 2, function(x){
    sprintf("%.1f", as.numeric(x))
  })
  S_num2 <- S_nums[2] 
  Table_name2 <- paste0("Table_S", S_num2)
  assign(Table_name2, Table_CP_WCMAE)
  
  method_order <- c("PCT", "BCa", "RPCT", "B_t", "NAPP")
  
  # Rank of the coverage probability (CMAE)
  CP_only_CMAE <- lapply(df_CP_CMAE, function(item){
    unlist(item[c("PCT", "BCa", "RPCT", "B_t", "NAPP")])
  })
  dist_CMAE <- lapply(CP_only_CMAE, function(x) abs(x - 95))
  rank_CMAE <- lapply(dist_CMAE, function(x) rank(x, ties.method = "min"))
  df_rank_CMAE <- lapply(rank_CMAE, function(x){
    data.frame(method = names(x),rank = as.integer(x))
  })
  All_rank_CMAE <- do.call(rbind, df_rank_CMAE)
  sum_rank_CMAE <- All_rank_CMAE %>%
    group_by(method, rank) %>%
    summarise(count = n(), .groups = "drop") %>%
    tidyr::complete(method = unique(All_rank_CMAE$method), rank = 1:5, fill = list(count = 0)) %>%
    tidyr::pivot_wider(names_from = rank, values_from = count, values_fill = 0)
  sum_rank_CMAE <- sum_rank_CMAE %>%
    mutate(method = factor(method, levels = method_order)) %>%
    arrange(method)
  All_sum_rank_CMAE[[sim_title_key]] <- sum_rank_CMAE
  
  # Rank of the coverage probability (WCMAE)
  CP_only_WCMAE <- lapply(df_CP_WCMAE, function(item){
    unlist(item[c("PCT", "BCa", "RPCT", "B_t", "NAPP")])
  })
  dist_WCMAE <- lapply(CP_only_WCMAE, function(x) abs(x - 95))
  rank_WCMAE <- lapply(dist_WCMAE, function(x) rank(x, ties.method = "min"))
  df_rank_WCMAE <- lapply(rank_WCMAE, function(x){
    data.frame(method = names(x), rank = as.integer(x))
  })
  All_rank_WCMAE <- do.call(rbind, df_rank_WCMAE)
  sum_rank_WCMAE <- All_rank_WCMAE %>%
    group_by(method, rank) %>%
    summarise(count = n(), .groups = "drop") %>%
    tidyr::complete(method = unique(All_rank_WCMAE$method), rank = 1:5, fill = list(count = 0)) %>%
    tidyr::pivot_wider(names_from = rank, values_from = count, values_fill = 0)
  sum_rank_WCMAE <- sum_rank_WCMAE %>%
    mutate(method = factor(method, levels = method_order)) %>%
    arrange(method)
  All_sum_rank_WCMAE[[sim_title_key]] <- sum_rank_WCMAE
  
  # Coverage probability falls
  cat_order <- c("92.5<", "92.5<=-<=97.5", ">97.5") 
  #CMAE
  categ_CMAE <- lapply(CP_only_CMAE, function(x){
    CP_val_CMAE <- unlist(x[c("PCT", "BCa", "RPCT", "B_t", "NAPP")])
    CP_cat_CMAE <- cut(
      CP_val_CMAE,
      breaks = c(-Inf, 92.5, 97.5, Inf),
      labels = c("92.5<", "92.5<=-<=97.5", ">97.5")
    )
    df_cat_CMAE <- data.frame(
      method = names(CP_val_CMAE),
      CP = CP_val_CMAE,
      category = CP_cat_CMAE
    )
    return(df_cat_CMAE)
  })
  All_cat_CMAE <- do.call(rbind, categ_CMAE) 
  sum_cat_CMAE <- All_cat_CMAE %>%
    group_by(method, category) %>%
    summarise(count = n(), .groups = "drop") %>%
    tidyr::complete(method = unique(All_cat_CMAE$method), category = c("92.5<", "92.5<=-<=97.5", ">97.5"), fill = list(count = 0)) %>%
    tidyr::pivot_wider(names_from = category, values_from = count, values_fill = 0)
  sum_cat_CMAE <- sum_cat_CMAE %>%
    mutate(method = factor(method, levels = method_order)) %>%
    arrange(method) %>%
    select(method, all_of(cat_order))
  All_sum_cat_CMAE[[sim_title_key]] <- sum_cat_CMAE
  
  #WCMAE
  categ_WCMAE <- lapply(CP_only_WCMAE, function(x){
    CP_val_WCMAE <- unlist(x[c("PCT", "BCa", "RPCT", "B_t", "NAPP")])
    CP_cat_WCMAE <- cut(
      CP_val_WCMAE,
      breaks = c(-Inf, 92.5, 97.5, Inf),
      labels = c("92.5<", "92.5<=-<=97.5", ">97.5")
    )
    df_cat_WCMAE <- data.frame(
      method = names(CP_val_WCMAE),
      CP = CP_val_WCMAE,
      category = CP_cat_WCMAE
    )
    return(df_cat_WCMAE)
  })
  All_cat_WCMAE <- do.call(rbind, categ_WCMAE) 
  sum_cat_WCMAE <- All_cat_WCMAE %>%
    group_by(method, category) %>%
    summarise(count = n(), .groups = "drop") %>%
    tidyr::complete(method = unique(All_cat_WCMAE$method), category = c("92.5<", "92.5<=-<=97.5", ">97.5"), fill = list(count = 0)) %>%
    tidyr::pivot_wider(names_from = category, values_from = count, values_fill = 0)
  sum_cat_WCMAE <- sum_cat_WCMAE %>%
    mutate(method = factor(method, levels = method_order)) %>%
    arrange(method) %>%
    select(method, all_of(cat_order))
  All_sum_cat_WCMAE[[sim_title_key]] <- sum_cat_WCMAE
  
  # Confidence interval width (CMAE)
  df_wid_CMAE <- list()
  for(IT in IT_keys){
    first_row <- TRUE
    for(HR in HR_keys){
      cells <- sub_res[[IT]][[HR]]
      df_wid_CMAE[[length(df_wid_CMAE) + 1]] <- data.frame(
        IT = if(first_row) as.numeric(IT) else "",
        HR = as.numeric(HR),
        PCT = cells$wid_CMAE["PCT"],
        BCa = cells$wid_CMAE["BCa"],
        RPCT = cells$wid_CMAE["RPCT"],
        B_t = cells$wid_CMAE["B_t"],
        NAPP = cells$wid_CMAE["NAPP"],
        Wald = cells$wid_MLE["Wald"]
      )
      first_row <- FALSE
    }
  }
  Table_wid_CMAE <- do.call(rbind, df_wid_CMAE)
  num_row_wid_CMAE <- Table_wid_CMAE$HR != ""
  Table_wid_CMAE[num_row_wid_CMAE, 3:8] <- apply(Table_wid_CMAE[num_row_wid_CMAE, 3:8], 2, function(x){
    sprintf("%.3f", as.numeric(x))
  })
  S_num3 <- S_nums[3] 
  Table_name3 <- paste0("Table_S", S_num3)
  assign(Table_name3, Table_wid_CMAE)
  
  # Confidence interval width (WCMAE)
  df_wid_WCMAE <- list()
  for(IT in IT_keys){
    first_row <- TRUE
    for(HR in HR_keys){
      cells <- sub_res[[IT]][[HR]]
      df_wid_WCMAE[[length(df_wid_WCMAE) + 1]] <- data.frame(
        IT = if(first_row) as.numeric(IT) else "",
        HR = as.numeric(HR),
        PCT = cells$wid_WCMAE["PCT"],
        BCa = cells$wid_WCMAE["BCa"],
        RPCT = cells$wid_WCMAE["RPCT"],
        B_t = cells$wid_WCMAE["B_t"],
        NAPP = cells$wid_WCMAE["NAPP"],
        Wald = cells$wid_MLE["Wald"]
      )
      first_row <- FALSE
    }
  }
  Table_wid_WCMAE <- do.call(rbind, df_wid_WCMAE)
  num_row_wid_WCMAE <- Table_wid_WCMAE$HR != ""
  Table_wid_WCMAE[num_row_wid_WCMAE, 3:8] <- apply(Table_wid_WCMAE[num_row_wid_WCMAE, 3:8], 2, function(x){
    sprintf("%.3f", as.numeric(x))
  })
  S_num4 <- S_nums[4] 
  Table_name4 <- paste0("Table_S", S_num4)
  assign(Table_name4, Table_wid_WCMAE)
  
  # Conditional bias
  df_CB <- list()
  for(IT in IT_keys){
    first_row <- TRUE
    for(HR in HR_keys){
      cells <- sub_res[[IT]][[HR]]
      df_CB[[length(df_CB) + 1]] <- data.frame(
        IT = if(first_row) as.numeric(IT) else "",
        HR = as.numeric(HR),
        CMAE = cells$CB["CMAE"],
        WCMAE = cells$CB["WCMAE"],
        MLE = cells$CB["MLE"]
      )
      first_row <- FALSE
    }
  }
  Table_CB <- do.call(rbind, df_CB)
  num_row_CB <- Table_CB$HR != ""
  Table_CB[num_row_CB, 3:5] <- apply(Table_CB[num_row_CB, 3:5], 2, function(x){
    sprintf("%.3f", as.numeric(x))
  })
  S_num5 <- S_nums[5] 
  Table_name5 <- paste0("Table_S", S_num5)
  assign(Table_name5, Table_CB)
}

# Make Table 3
# Rank of the coverage probability (CMAE)
All_rank_CMAE_com <- do.call(rbind, All_sum_rank_CMAE)
All_rank_CMAE_sum <- All_rank_CMAE_com %>%
  group_by(method) %>%
  summarise(across(`1`:`5`, sum))
All_rank_CMAE_table <- All_rank_CMAE_sum %>%
  pivot_longer(cols = `1`:`5`, names_to = "rank", values_to = "value") %>%
  group_by(method) %>%
  mutate(total = sum(value), prop = value / total * 100, combined = sprintf("%d (%.1f)", value, prop)) %>%
  select(- value, - total, - prop) %>%
  pivot_wider(names_from = method, values_from = combined) %>%
  arrange(as.numeric(rank))
All_rank_CMAE_table <- All_rank_CMAE_table %>%
  mutate(Estimator = ifelse(row_number() == 1, "CMAE", "")) %>%
  relocate(Estimator, .before = 1)

# Rank of the coverage probability (WCMAE)
All_rank_WCMAE_com <- do.call(rbind, All_sum_rank_WCMAE)
All_rank_WCMAE_sum <- All_rank_WCMAE_com %>%
  group_by(method) %>%
  summarise(across(`1`:`5`, sum))
All_rank_WCMAE_table <- All_rank_WCMAE_sum %>%
  pivot_longer(cols = `1`:`5`, names_to = "rank", values_to = "value") %>%
  group_by(method) %>%
  mutate(total = sum(value), prop = value / total * 100, combined = sprintf("%d (%.1f)", value, prop)) %>%
  select(- value, - total, - prop) %>%
  pivot_wider(names_from = method, values_from = combined) %>%
  arrange(as.numeric(rank))
All_rank_WCMAE_table <- All_rank_WCMAE_table %>%
  mutate(Estimator = ifelse(row_number() == 1, "WCMAE", "")) %>%
  relocate(Estimator, .before = 1)

# Table 1, Table 2
Table_1_2_row_CMAE <- c("PCT", "BCa", "RPCT", "B_t", "NAPP")
Table_1_2_row_WCMAE <- c("PCT", "BCa", "RPCT", "B_t", "NAPP", "Wald")
HR_val <- c(0.5, 0.6, 0.7, 0.8)
IT_val <- c(0.35, 0.5, 0.7)
estim <- c(
  "CMAE", rep(" ", 4),
  "WCMAE", rep(" ", 4),
  "MLE"
)

# Table 1
sub_Table_S1.1 <- subset(Table_S1.1, HR %in% HR_val)
sub_Table_S1.1$IT <- rep(IT_val, each = 4)
Table_1_CMAE <- data_frame(method = Table_1_2_row_CMAE)
for(n in seq_along(IT_val)){
  start_row <- (n - 1)*length(HR_val) + 1
  end_row <- n*length(HR_val)
  sub <- sub_Table_S1.1[start_row:end_row, ]      
  sub <- sub[match(HR_val, sub$HR), ]         
  Table_1_CMAE <- cbind(Table_1_CMAE, t(sub[, Table_1_2_row_CMAE]))
}
colnames(Table_1_CMAE)[- 1] <- rep(HR_val, times = length(IT_val))
row.names(Table_1_CMAE) <- NULL
sub_Table_S2.1 <- subset(Table_S2.1, HR %in% HR_val)
sub_Table_S2.1$IT <- rep(IT_val, each = 4)
Table_1_WCMAE <- data_frame(method = Table_1_2_row_WCMAE)
for(n in seq_along(IT_val)){
  start_row <- (n - 1)*length(HR_val) + 1
  end_row <- n*length(HR_val)
  sub <- sub_Table_S2.1[start_row:end_row, ]      
  sub <- sub[match(HR_val, sub$HR), ]         
  Table_1_WCMAE <- cbind(Table_1_WCMAE, t(sub[, Table_1_2_row_WCMAE]))
}
colnames(Table_1_WCMAE)[- 1] <- rep(HR_val, times = length(IT_val))
row.names(Table_1_WCMAE) <- NULL
Table_1 <- rbind(Table_1_CMAE, Table_1_WCMAE)
Table_1 <- cbind(estimator = estim, Table_1)

# Table 2
sub_Table_S1.2 <- subset(Table_S1.2, HR %in% HR_val)
sub_Table_S1.2$IT <- rep(IT_val, each = 4)
Table_2_CMAE <- data_frame(method = Table_1_2_row_CMAE)
for(n in seq_along(IT_val)){
  start_row <- (n - 1)*length(HR_val) + 1
  end_row <- n*length(HR_val)
  sub <- sub_Table_S1.2[start_row:end_row, ]      
  sub <- sub[match(HR_val, sub$HR), ]         
  Table_2_CMAE <- cbind(Table_2_CMAE, t(sub[, Table_1_2_row_CMAE]))
}
colnames(Table_2_CMAE)[- 1] <- rep(HR_val, times = length(IT_val))
row.names(Table_2_CMAE) <- NULL
sub_Table_S2.2 <- subset(Table_S2.2, HR %in% HR_val)
sub_Table_S2.2$IT <- rep(IT_val, each = 4)
Table_2_WCMAE <- data_frame(method = Table_1_2_row_WCMAE)
for(n in seq_along(IT_val)){
  start_row <- (n - 1)*length(HR_val) + 1
  end_row <- n*length(HR_val)
  sub <- sub_Table_S2.2[start_row:end_row, ]      
  sub <- sub[match(HR_val, sub$HR), ]         
  Table_2_WCMAE <- cbind(Table_2_WCMAE, t(sub[, Table_1_2_row_WCMAE]))
}
colnames(Table_2_WCMAE)[- 1] <- rep(HR_val, times = length(IT_val))
row.names(Table_2_WCMAE) <- NULL
Table_2 <- rbind(Table_2_CMAE, Table_2_WCMAE)
Table_2 <- cbind(estimator = estim, Table_2)

# Table 3-1
Table_3_1 <- bind_rows(
  All_rank_CMAE_table,
  All_rank_WCMAE_table
)

# Coverage probability falls (CMAE)
All_cat_CMAE_com <- do.call(rbind, All_sum_cat_CMAE)
All_cat_CMAE_sum <- All_cat_CMAE_com %>%
  group_by(method) %>%
  summarise(
    `92.5<` = sum(`92.5<`),
    `92.5<=-<=97.5` = sum(`92.5<=-<=97.5`),
    `>97.5` = sum(`>97.5`)
  )
All_cat_CMAE_table <- All_cat_CMAE_sum %>%
  pivot_longer(cols = c(`92.5<`, `92.5<=-<=97.5`, `>97.5`), names_to = "category", values_to = "value") %>%
  group_by(method) %>%
  mutate(total = sum(value), prop = value / total * 100, combined = sprintf("%d (%.1f)", value, prop)) %>%
  select(- value, - total, - prop) %>%
  pivot_wider(names_from = method, values_from = combined) %>%
  arrange(category)
All_cat_CMAE_table <- All_cat_CMAE_table %>%
  mutate(Estimator = "CMAE") %>%
  relocate(Estimator, .before = 1)

# Coverage probability falls (WCMAE)
All_cat_WCMAE_com <- do.call(rbind, All_sum_cat_WCMAE)
All_cat_WCMAE_sum <- All_cat_WCMAE_com %>%
  group_by(method) %>%
  summarise(
    `92.5<` = sum(`92.5<`),
    `92.5<=-<=97.5` = sum(`92.5<=-<=97.5`),
    `>97.5` = sum(`>97.5`)
  )
All_cat_WCMAE_table <- All_cat_WCMAE_sum %>%
  pivot_longer(cols = c(`92.5<`, `92.5<=-<=97.5`, `>97.5`), names_to = "category", values_to = "value") %>%
  group_by(method) %>%
  mutate(total = sum(value), prop = value / total * 100, combined = sprintf("%d (%.1f)", value, prop)) %>%
  select(- value, - total, - prop) %>%
  pivot_wider(names_from = method, values_from = combined) %>%
  arrange(category)
All_cat_WCMAE_table <- All_cat_WCMAE_table %>%
  mutate(Estimator = "WCMAE") %>%
  relocate(Estimator, .before = 1)

# Table 3-2
Table_3_2 <- bind_rows(All_cat_CMAE_table, All_cat_WCMAE_table)
Table_3_2 <- Table_3_2 %>%
  arrange(category)