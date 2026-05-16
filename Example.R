# Section 5 Example 

# Load Package
library(survival)

# Load data
#load("ENZAMET data.Rdata")

# Basic information for the ENZAMET study
alp <- 0.025 
IT <- 245/470 
alp_SF <- function (t) 2*(1 - pnorm(qnorm(1 - alp/2)/sqrt(t))) 
bou_IA <- qnorm(1 - alp_SF(IT)) 
HR_pla <- 0.75 
nl_HR_pla <- - log(HR_pla) 

# Cox regression
Cox <- coxph(Surv(surv, cens) ~ rx, data = IPD)
coef <- summary(Cox)$coefficients

# MLE
nl_HR_MLE <- - coef[1] 

# CMAE
bias_MLE <- coef[3]*(dnorm((nl_HR_MLE - bou_IA*coef[3])/coef[3])/pnorm((nl_HR_MLE - bou_IA*coef[3])/coef[3])) 
nl_HR_CMAE <- nl_HR_MLE - bias_MLE 
HR_CMAE <- 1/exp(nl_HR_CMAE) 

# WCMAE
c_hat <- (nl_HR_MLE - nl_HR_pla)^2/((nl_HR_MLE - nl_HR_pla)^2 + coef[3]^2) 
theta_ast <- c_hat*nl_HR_MLE + (1 - c_hat)*nl_HR_pla
bias_theta_ast <- coef[3]*(dnorm((theta_ast - bou_IA*coef[3])/coef[3])/pnorm((theta_ast - bou_IA*coef[3])/coef[3])) 
nl_HR_WCMAE <- nl_HR_MLE - bias_theta_ast 
HR_WCMAE <- 1/exp(nl_HR_WCMAE) 

# Settings for calculation of CIs
set.seed(123456)
N_boot <- 1000 
N_re <- 25 
N_row <- nrow(IPD)

# Lists for CIs
nl_HR_CMAE_1000 <- numeric(N_boot)
t_asts_CMAE <- numeric(N_boot)
nl_HR_WCMAE_1000 <- numeric(N_boot)
t_asts_WCMAE <- numeric(N_boot)

# Calculation of CIs
for(j in 1:N_boot){
  re_ind <- sample(1:N_row, N_row, replace = TRUE)
  re_dat <- IPD[re_ind, ]
  
  Cox_boot <- coxph(Surv(surv, cens) ~ rx, data = re_dat)
  coef_boot <- summary(Cox_boot)$coefficients
  nl_HR_MLE_boot <- - coef_boot[1]
  
  bias_MLE_boot <- coef_boot[3]*(dnorm((nl_HR_MLE_boot - bou_IA*coef_boot[3])/coef_boot[3])/pnorm((nl_HR_MLE_boot - bou_IA*coef_boot[3])/coef_boot[3]))
  nl_HR_CMAE_boot <- nl_HR_MLE_boot - bias_MLE_boot
  nl_HR_CMAE_1000[j] <- nl_HR_CMAE_boot
  
  c_hat_boot <- (nl_HR_MLE_boot - nl_HR_pla)^2/((nl_HR_MLE_boot - nl_HR_pla)^2 + coef_boot[3]^2)
  theta_ast_boot <- c_hat_boot*nl_HR_MLE_boot + (1 - c_hat_boot)*nl_HR_pla
  bias_theta_ast_boot <- coef_boot[3]*(dnorm((theta_ast_boot - bou_IA*coef_boot[3])/coef_boot[3])/pnorm((theta_ast_boot - bou_IA*coef_boot[3])/coef_boot[3]))
  nl_HR_WCMAE_boot <- nl_HR_MLE_boot - bias_theta_ast_boot
  nl_HR_WCMAE_1000[j] <- nl_HR_WCMAE_boot
  
  # B-t method
  nl_HR_CMAE_re <- numeric(N_re) 
  diff_CMAE <- numeric(N_re) 
  nl_HR_WCMAE_re <- numeric(N_re)
  diff_WCMAE <- numeric(N_re)
  
  for(k in 1:N_re){
    re_re_ind <- sample(1:N_row, N_row, replace = TRUE) 
    re_re_dat <- re_dat[re_re_ind, ]
    
    Cox_re_boot <- coxph(Surv(surv, cens) ~ rx, data = re_re_dat)
    coef_re_boot <- summary(Cox_re_boot)$coefficients
    nl_HR_MLE_re_boot <- - coef_re_boot[1]
    
    bias_MLE_re_boot <- coef_re_boot[3]*(dnorm((nl_HR_MLE_re_boot - bou_IA*coef_re_boot[3])/coef_re_boot[3])/pnorm((nl_HR_MLE_re_boot - bou_IA*coef_re_boot[3])/coef_re_boot[3]))
    nl_HR_CMAE_re_boot <- nl_HR_MLE_re_boot - bias_MLE_re_boot
    nl_HR_CMAE_re[k] <- nl_HR_CMAE_re_boot
    
    c_hat_re_boot <- (nl_HR_MLE_re_boot - nl_HR_pla)^2/((nl_HR_MLE_re_boot - nl_HR_pla)^2 + coef_re_boot[3]^2)
    theta_ast_re_boot <- c_hat_re_boot*nl_HR_MLE_re_boot + (1 - c_hat_re_boot)*nl_HR_pla
    bias_theta_ast_re_boot <- coef_re_boot[3]*(dnorm((theta_ast_re_boot - bou_IA*coef_re_boot[3])/coef_re_boot[3])/pnorm((theta_ast_re_boot - bou_IA*coef_re_boot[3])/coef_re_boot[3]))
    nl_HR_WCMAE_re_boot <- nl_HR_MLE_re_boot - bias_theta_ast_re_boot
    nl_HR_WCMAE_re[k] <- nl_HR_WCMAE_re_boot
  }
  
  theta_ast2_dot_CMAE <- sum(nl_HR_CMAE_re)/N_re 
  theta_ast2_dot_WCMAE <- sum(nl_HR_WCMAE_re)/N_re 
  
  for(k in 1:N_re){
    diff_CMAE[k] <- theta_ast2_dot_CMAE - nl_HR_CMAE_re[k]
    diff_WCMAE[k] <- theta_ast2_dot_WCMAE - nl_HR_WCMAE_re[k]
  }
  
  se_CMAE <- (sum(diff_CMAE^2)/(N_re - 1))^(1/2) 
  t_ast_CMAE <- (nl_HR_CMAE_boot - nl_HR_CMAE)/se_CMAE
  t_asts_CMAE[j] <- t_ast_CMAE
  se_WCMAE <- (sum(diff_WCMAE^2)/(N_re - 1))^(1/2) 
  t_ast_WCMAE <- (nl_HR_WCMAE_boot - nl_HR_WCMAE)/se_WCMAE
  t_asts_WCMAE[j] <- t_ast_WCMAE
}

# PCT method
per_CMAE <- quantile(nl_HR_CMAE_1000, c(0.025, 0.975)) 
l_p_CMAE <- 1/exp(per_CMAE[2])
u_p_CMAE <- 1/exp(per_CMAE[1])
per_WCMAE <- quantile(nl_HR_WCMAE_1000, c(0.025, 0.975)) 
l_p_WCMAE <- 1/exp(per_WCMAE[2])
u_p_WCMAE <- 1/exp(per_WCMAE[1])

# BCa method
loo_CMAE <- numeric(N_row) 
top_CMAE <- numeric(N_row) 
loo_WCMAE <- numeric(N_row) 
top_WCMAE <- numeric(N_row) 

for(l in 1:N_row){
  lth_dat <- IPD[-l, ]
  
  lth_Cox <- coxph(Surv(surv, cens) ~ rx, data = lth_dat)
  lth_coef <- summary(lth_Cox)$coefficients
  lth_nl_HR_MLE <- - lth_coef[1]
  
  lth_bias_MLE <- lth_coef[3]*(dnorm((lth_nl_HR_MLE - bou_IA*lth_coef[3])/lth_coef[3])/pnorm((lth_nl_HR_MLE - bou_IA*lth_coef[3])/lth_coef[3]))
  lth_nl_HR_CMAE <- lth_nl_HR_MLE - lth_bias_MLE
  loo_CMAE[l] <- lth_nl_HR_CMAE
  
  lth_c_hat <- (lth_nl_HR_MLE - nl_HR_pla)^2/((lth_nl_HR_MLE - nl_HR_pla)^2 + lth_coef[3]^2)
  lth_theta_ast <- lth_c_hat*lth_nl_HR_MLE + (1 - lth_c_hat)*nl_HR_pla
  lth_bias_theta_ast <-  lth_coef[3]*(dnorm((lth_theta_ast - bou_IA*lth_coef[3])/lth_coef[3])/pnorm((lth_theta_ast - bou_IA*lth_coef[3])/lth_coef[3]))
  lth_nl_HR_WCMAE <- lth_nl_HR_MLE - lth_bias_theta_ast
  loo_WCMAE[l] <- lth_nl_HR_WCMAE
}

theta_dot_CMAE <- sum(loo_CMAE)/N_row
theta_dot_WCMAE <- sum(loo_WCMAE)/N_row

for(l in 1:N_row){
  top_CMAE[l] <- theta_dot_CMAE - loo_CMAE[l]
  top_WCMAE[l] <- theta_dot_WCMAE - loo_WCMAE[l]
}

acc_CMAE <- (sum(top_CMAE^3))/(6*(sum(top_CMAE^2))^(3/2))
prop_CMAE <- sum(nl_HR_CMAE_1000 < nl_HR_CMAE)/N_boot
z0_CMAE <- qnorm(prop_CMAE)
acc_WCMAE <- (sum(top_WCMAE^3))/(6*(sum(top_WCMAE^2))^(3/2))
prop_WCMAE <- sum(nl_HR_WCMAE_1000 < nl_HR_WCMAE)/N_boot
z0_WCMAE <- qnorm(prop_WCMAE)

alp1_CMAE <- pnorm(z0_CMAE + (z0_CMAE + qnorm(0.025))/(1 - acc_CMAE*(z0_CMAE + qnorm(0.025)))) 
alp2_CMAE <- pnorm(z0_CMAE + (z0_CMAE + qnorm(0.975))/(1 - acc_CMAE*(z0_CMAE + qnorm(0.975)))) 
bca_q_CMAE <- quantile(nl_HR_CMAE_1000, c(alp1_CMAE, alp2_CMAE))
l_bca_CMAE <- 1/exp(bca_q_CMAE[2])
u_bca_CMAE <- 1/exp(bca_q_CMAE[1])
alp1_WCMAE <- pnorm(z0_WCMAE + (z0_WCMAE + qnorm(0.025))/(1 - acc_WCMAE*(z0_WCMAE + qnorm(0.025)))) 
alp2_WCMAE <- pnorm(z0_WCMAE + (z0_WCMAE + qnorm(0.975))/(1 - acc_WCMAE*(z0_WCMAE + qnorm(0.975)))) 
bca_q_WCMAE <- quantile(nl_HR_WCMAE_1000, c(alp1_WCMAE, alp2_WCMAE))
l_bca_WCMAE <- 1/exp(bca_q_WCMAE[2])
u_bca_WCMAE <- 1/exp(bca_q_WCMAE[1])

# RPCT method
l_rp_CMAE <- 1/exp(2*nl_HR_CMAE - per_CMAE[1])
u_rp_CMAE <- 1/exp(2*nl_HR_CMAE - per_CMAE[2])
l_rp_WCMAE <- 1/exp(2*nl_HR_WCMAE - per_WCMAE[1])
u_rp_WCMAE <- 1/exp(2*nl_HR_WCMAE - per_WCMAE[2])

# B-t method
sort_t_ast_CMAE <- sort(t_asts_CMAE)
l_t_CMAE <- 1/exp(nl_HR_CMAE - sort_t_ast_CMAE[0.025*N_boot]*coef[3])
u_t_CMAE <- 1/exp(nl_HR_CMAE - sort_t_ast_CMAE[0.975*N_boot]*coef[3])
sort_t_ast_WCMAE <- sort(t_asts_WCMAE)
l_t_WCMAE <- 1/exp(nl_HR_WCMAE - sort_t_ast_WCMAE[0.025*N_boot]*coef[3])
u_t_WCMAE <- 1/exp(nl_HR_WCMAE - sort_t_ast_WCMAE[0.975*N_boot]*coef[3])

# NAPP method
var_CMAE <- var(nl_HR_CMAE_1000) 
sd_CMAE <- sqrt(var_CMAE)
l_na_CMAE <- 1/exp(nl_HR_CMAE + qnorm(1 - alp)*sd_CMAE)
u_na_CMAE <- 1/exp(nl_HR_CMAE - qnorm(1 - alp)*sd_CMAE)
var_WCMAE <- var(nl_HR_WCMAE_1000) 
sd_WCMAE <- sqrt(var_WCMAE)
l_na_WCMAE <- 1/exp(nl_HR_WCMAE + qnorm(1 - alp)*sd_WCMAE)
u_na_WCMAE <- 1/exp(nl_HR_WCMAE - qnorm(1 - alp)*sd_WCMAE)

# Result (Table 4)
CMAE_row <- data.frame(
  Method = "CMAE",
  HR = round(HR_CMAE, 2),
  PCT = sprintf("%.2f–%.2f", l_p_CMAE, u_p_CMAE),
  BCa = sprintf("%.2f–%.2f", l_bca_CMAE, u_bca_CMAE),
  RPCT = sprintf("%.2f–%.2f", l_rp_CMAE, u_rp_CMAE),
  B_t = sprintf("%.2f–%.2f", l_t_CMAE, u_t_CMAE),
  NAPP = sprintf("%.2f–%.2f", l_na_CMAE, u_na_CMAE)
)
WCMAE_row <- data.frame(
  Method = "WCMAE",
  HR = round(HR_WCMAE, 2),
  PCT = sprintf("%.2f–%.2f", l_p_WCMAE, u_p_WCMAE),
  BCa = sprintf("%.2f–%.2f", l_bca_WCMAE, u_bca_WCMAE),
  RPCT = sprintf("%.2f–%.2f", l_rp_WCMAE, u_rp_WCMAE),
  B_t = sprintf("%.2f–%.2f", l_t_WCMAE, u_t_WCMAE),
  NAPP = sprintf("%.2f–%.2f", l_na_WCMAE, u_na_WCMAE)
)

# Table 4
Table_4 <- rbind(CMAE_row, WCMAE_row)