# Import required libraries
library(GJRM)
library(dplyr)
library(pROC)
library(modelsummary)
library(flextable)
library(officer)
library(tibble)

### Set the working directory
# setwd("")

### Clear the work space
rm(list = ls())

#################### DATA IMPORT AND PREP ####################
### Read in data
df = read.csv("combined_dataset_3cat_builtenv.csv")
df = df[complete.cases(df), ] # remove NAs

# Define new variables
df$adopter_carshare = ifelse(df$frequency_carshare>1,1,0)
df$adopter_bikeshare = ifelse(df$frequency_bikeshare>1,1,0)
df$adopter_scootershare = ifelse(df$frequency_scootershare>1,1,0)
df$pop_10k_density = df$pop_km2/10000
df$cycleways_km_density = df$cycleways_km2/1000
df$mean_dist_nearest_stn_km = df$mean_dist_nearest_stn/1000

# Create a vector of column names to convert
cols_to_factor <- c("studyarea","income_cat", "frequency_ownscooter", 
                    "frequency_owncar","frequency_ownbike", "edu_cat","hh_cars")

# Apply the factor function and update the data frame
df[cols_to_factor] = lapply(df[cols_to_factor], factor)

# Relevel factor variable
df$studyarea = relevel(df$studyarea, ref = "Vienna")

# Create separate dfs
vi = df[df$studyarea =="Vienna", ]
la = df[df$studyarea =="Lower Austria", ]
to = df[df$studyarea =="Toronto", ]

# Create dfs for pooled models
vi_la = rbind(vi, la)
vi_to = rbind(vi, to)

# Correlation matrix
cor(vi[,c("frequency_carshare","frequency_bikeshare","frequency_scootershare")])
cor(la[,c("frequency_carshare","frequency_bikeshare","frequency_scootershare")])
cor(to[,c("frequency_carshare","frequency_bikeshare","frequency_scootershare")])

#################### NAIVE TRANSFER ####################
##### Null model
# Use a list of 3 equations
f_list_null <- list(adopter_carshare ~ 1, adopter_bikeshare  ~ 1, adopter_scootershare ~ 1)

# 2. Fit the trivariate model
# Model = "T" stands for trivariate Binary
# copula = "N" uses the Gaussian Copula, making this a Trivariate Probit
# fit_gjrm_logit <- gjrm(f_list, data = vi, model = "T", margins=c("logit","logit","logit"), copula="N")
fit_gjrm_probit_null = gjrm(f_list_null, data = vi, model = "T", 
                        margins=c("probit","probit","probit"), copula="N")

# 3. Check results
summary(fit_gjrm_probit_null)
ll_null = logLik(fit_gjrm_probit_null)

##### Full model
# 1. Define the marginal formulas
# We use a list of 3 equations
f_list = list(adopter_carshare ~ (age + male + hh_cars + wfh_frequent
                                  + pop_10k_density), 
               adopter_bikeshare  ~ (age + employed + income_cat 
                                     + frequency_ownbike + frequency_ownscooter 
                                     + cycleways_km_density), 
               adopter_scootershare ~ (age + male + income_cat 
                                       + frequency_ownscooter + frequency_ownbike 
                                       + bikeshare_stations_count))

# 2. Fit the trivariate model
fit_gjrm_probit = gjrm(f_list, data = vi, model = "T", 
                        margins=c("probit","probit","probit"), copula="N")

# 3. Check results
s = summary(fit_gjrm_probit)
ll_full = logLik(fit_gjrm_probit)
AIC(fit_gjrm_probit)
BIC(fit_gjrm_probit)

mcfadden_rho = 1-(ll_full/ll_null)
print(mcfadden_rho)

### Set the working directory
# setwd("")

cm <- c(
  "(Intercept)" = "Constant",
  "Equation1"  = "Carshare",
  "age"         = "Age",
  "male" = "Male [0/1]",
  "pop_10k_density" = "Population density (10,000 people/sqkm)",
  "hh_cars1" = "Number of household cars: 1",
  "hh_cars2" = "Number of household cars: 2",
  "hh_cars2+" = "Number of household cars: 3+",
  "wfh_frequent" = "Frequently works from home [0/1]",
  "employed" = "Employed [0/1]",
  "cycleways_km_density" = "Cycleways density (km/sqkm)",
  "frequency_ownbike2" = "Frequency of own bike use: Infrequent",
  "frequency_ownbike3" = "Frequency of own bike use: Frequent",
  "frequency_ownscooter2" = "Frequency of own e-scooter use: Infrequent",
  "frequency_ownscooter3" = "Frequency of own e-scooter use: Frequent",
  "income_catLow" = "Household income: Low",
  "income_catLow-medium" = "Household income: Low-medium",
  "income_catMedium-high" = "Household income: Medium-high",
  "income_catOther" = "Household income: Other",
  "bikeshare_stations_count" = "Number of bikeshare stations near home location"
)

# Save as a modelsummary object
ft = modelsummary(fit_gjrm_probit, shape = term ~ component + statistic, 
                   coef_rename = cm,
                   estimate = "{estimate} ({statistic})", 
                   statistic = "{stars}", 
                   stars = TRUE, include_reference = TRUE,
                   output="flextable"
                   )

# Format flextable containing estimates
ft <- ft %>% 
  autofit() %>% 
  fontsize(size = 10, part = "all") %>% 
  font(fontname = "Times New Roman", part = "all")

# Extract the correlations (theta)
# 1. Create a clean df
theta_results <- data.frame(
  Pair = c("Carshare - Bikeshare (1-2)", 
           "Carshare - Scootershare (1-3)", 
           "Bikeshare - Scootershare (2-3)"),
  
  # Point Estimates
  Estimate = c(s$theta12, s$theta13, s$theta23),
  
  # Lower Confidence Bounds
  CI_Lower = c(s$CItheta12[1], s$CItheta13[1], s$CItheta23[1]),
  
  # Upper Confidence Bounds
  CI_Upper = c(s$CItheta12[2], s$CItheta13[2], s$CItheta23[2])
)

# 2. Add a significance column
theta_results$Significant <- ifelse(
  (theta_results$CI_Lower > 0 | theta_results$CI_Upper < 0), 
  "Yes", "No"
)

# Save theta table as flextable
ft_theta <- flextable(theta_results) %>%
  set_header_labels(
    Pair = "Pair",
    Estimate = "Correlation",
    CI_Lower = "95% CI Lower",
    CI_Upper = "95% CI Upper"
  ) %>%
  colformat_double(digits = 3) %>%
  fontsize(size = 10, part = "all") %>% 
  font(fontname = "Times New Roman", part = "all")
  autofit()

##### Predictions
# Define a helper function to calculate the Mean and 95% CI
calc_stats <- function(x) {
  c(Mean = mean(x, na.rm = TRUE),
    Lower_CI = quantile(x, probs = 0.025, na.rm = TRUE),
    Upper_CI = quantile(x, probs = 0.975, na.rm = TRUE))
}

# function for bootstrap predictions
simulate_joint_model <- function(data, model, n_iter, n_sample) {
  
  results_list <- list() # Store results of each iteration
  
  # Initialize progress bar
  pb <- txtProgressBar(min = 0, max = n_iter, style = 3)
  
  for (i in 1:n_iter) {
    
    # 1. Subsample & ensure joint observations exist (Bootstrap)
    repeat {
      idx <- sample(1:nrow(data), n_sample, replace = TRUE)
      df_s <- data[idx, ]
      
      obs_joint <- as.numeric(df_s$adopter_carshare == 1 & 
                                df_s$adopter_bikeshare == 1 & 
                                df_s$adopter_scootershare == 1)
      
      if (sum(obs_joint) > 0) break 
    }
    
    # 2. Extract marginal predictions
    p1 <- predict(model, newdata = df_s, eq = 1, type = "response")
    p2 <- predict(model, newdata = df_s, eq = 2, type = "response")
    p3 <- predict(model, newdata = df_s, eq = 3, type = "response")
    
    # 3. Calculate joint probabilities
    # Note: Row-wise copula probability is the bottleneck here
    p_joint <- sapply(1:nrow(df_s), function(j) {
      copula.prob(model, y1=1, y2=1, y3=1, newdata = df_s[j, ])$p123
    })
    
    # 4. Store metrics for this iteration
    results_list[[i]] <- data.frame(
      iteration = i,
      auc_cs = as.numeric(pROC::auc(df_s$adopter_carshare, as.numeric(p1), quiet = TRUE)),
      auc_bs = as.numeric(pROC::auc(df_s$adopter_bikeshare, as.numeric(p2), quiet = TRUE)),
      auc_ss = as.numeric(pROC::auc(df_s$adopter_scootershare, as.numeric(p3), quiet = TRUE)),
      brier_cs = mean((p1 - df_s$adopter_carshare)^2),
      brier_bs = mean((p2 - df_s$adopter_bikeshare)^2),
      brier_ss = mean((p3 - df_s$adopter_scootershare)^2),
      auc_joint = as.numeric(pROC::auc(obs_joint, p_joint, quiet = TRUE)),
      brier_joint = mean((p_joint - obs_joint)^2),
      mean_p_joint = mean(p_joint),
      obs_p_joint = mean(obs_joint)
    )
    
    setTxtProgressBar(pb, i)
  }
  
  close(pb)
  
  # Combine all iterations into a single data frame
  final_results <- do.call(rbind, results_list)
  return(final_results)
}

# Simulate predictions on different datasets
vi_pred = simulate_joint_model(vi, fit_gjrm_probit, n_iter = 1, n_sample = nrow(vi)) 
la_pred_bootstrap = simulate_joint_model(la, fit_gjrm_probit, n_iter = 100, n_sample = 500) 
to_pred_bootstrap = simulate_joint_model(to, fit_gjrm_probit, n_iter = 100, n_sample = 500) 

vi_pred_summary <- as.data.frame(t(apply(vi_pred[, c("auc_cs", "auc_bs", "auc_ss","auc_joint", 
                                                    "brier_cs", "brier_bs", "brier_ss", "brier_joint")], 2, calc_stats)))
la_pred_bootstrap_summary <- as.data.frame(t(apply(la_pred_bootstrap[, c("auc_cs", "auc_bs", "auc_ss","auc_joint", 
                                         "brier_cs", "brier_bs", "brier_ss", "brier_joint")], 2, calc_stats)))
to_pred_bootstrap_summary <- as.data.frame(t(apply(to_pred_bootstrap[, c("auc_cs", "auc_bs", "auc_ss","auc_joint", 
                                                                         "brier_cs", "brier_bs", "brier_ss", "brier_joint")], 2, calc_stats)))

# Convert index to a column
vi_pred_summary <- vi_pred_summary %>%
  rownames_to_column(var = "Metric")
la_pred_bootstrap_summary <- la_pred_bootstrap_summary %>%
  rownames_to_column(var = "Metric")
to_pred_bootstrap_summary <- to_pred_bootstrap_summary %>%
  rownames_to_column(var = "Metric")

# Save prediction tables as flextable
ft_vi_pred <- flextable(vi_pred_summary) %>%
  set_header_labels( values = c(
    "Metric",
    "Mean",
    "95% CI Lower",
    "95% CI Upper")
  ) %>%
  colformat_double(digits = 3) %>%
  fontsize(size = 10, part = "all") %>% 
  font(fontname = "Times New Roman", part = "all") %>% 
  autofit()

# Save prediction tables as flextable
ft_la_pred <- flextable(la_pred_bootstrap_summary) %>%
  set_header_labels( values = c(
    "Metric",
    "Mean",
    "95% CI Lower",
    "95% CI Upper")
  ) %>%
  colformat_double(digits = 3) %>%
  fontsize(size = 10, part = "all") %>% 
  font(fontname = "Times New Roman", part = "all") %>% 
  autofit()

# Save prediction tables as flextable
ft_to_pred <- flextable(to_pred_bootstrap_summary) %>%
  set_header_labels( values = c(
    "Metric",
    "Mean",
    "95% CI Lower",
    "95% CI Upper")
  ) %>%
  colformat_double(digits = 3) %>%
  fontsize(size = 10, part = "all") %>% 
  font(fontname = "Times New Roman", part = "all") %>% 
  autofit()

# Save tables to word document
doc <- read_docx() %>%
  body_add_flextable(value = ft) %>%
  body_add_par(value = "") %>%
  body_add_flextable(value = ft_theta) %>%
  body_add_par(value = "") %>%
  body_add_flextable(value = ft_vi_pred) %>%
  body_add_par(value = "") %>%
  body_add_flextable(value = ft_la_pred) %>%
  body_add_par(value = "") %>%
  body_add_flextable(value = ft_to_pred) %>%
  body_end_section_landscape() %>%
  print(target = "Naive transfer model results v2.docx")  

#################### KNOWLEDGE TRANSFER MODELS ####################
##### Vienna to Lower Austria

# 1. Store formulas for each equation
formula_vi_cs = fit_gjrm_probit$formula[[1]]
formula_vi_bs = fit_gjrm_probit$formula[[2]]
formula_vi_ss = fit_gjrm_probit$formula[[3]]

# 2. Extract Slopes for each equation (Excluding Intercept and Thetas)
end_idx_cs = fit_gjrm_probit$X1.d2
coefs_cs = fit_gjrm_probit$coefficients[2:end_idx_cs]

end_idx_bs = (end_idx_cs) + fit_gjrm_probit$X2.d2
coefs_bs = fit_gjrm_probit$coefficients[(end_idx_cs+2):end_idx_bs]

end_idx_ss = end_idx_bs + fit_gjrm_probit$X3.d2
coefs_ss = fit_gjrm_probit$coefficients[(end_idx_bs+2):end_idx_ss]

## Bootstrap KT predictions - LA
n_iter <- 1
n_sample <- 600 
results_kt_la <- data.frame(iter = 1:n_iter, auc_cs = NA, auc_bs = NA, auc_ss = NA, 
                         brier_cs = NA, brier_bs = NA, brier_ss = NA,
                         mean_joint_p = NA, obs_joint_p = NA, auc_joint = NA, brier_joint = NA)

start_time <- Sys.time()
for(i in 1:n_iter) {
  
  # 1. Subsample
  idx <- sample(1:nrow(la), n_sample)
  df_s <- la[idx, ]
  
  obs_joint = as.numeric(df_s$adopter_carshare == 1 & 
                           df_s$adopter_bikeshare == 1 & 
                           df_s$adopter_scootershare == 1)
  
  # Ensure there is at least one response with all outcomes being 1
  while (mean(obs_joint) == 0) {
    idx <- sample(1:nrow(la), n_sample)
    df_s <- la[idx, ]
    obs_joint = as.numeric(df_s$adopter_carshare == 1 & 
                             df_s$adopter_bikeshare == 1 & 
                             df_s$adopter_scootershare == 1)
  }
  
  # 1. Get the design matrix for the target data
  X_cs = model.matrix(formula_vi_cs, data = df_s)
  X_bs = model.matrix(formula_vi_bs, data = df_s)
  X_ss = model.matrix(formula_vi_ss, data = df_s)
  
  # 2. Subset the design matrix to match the slopes
  X_cs_slopes = X_cs[, 2:ncol(X_cs)]
  X_bs_slopes = X_bs[, 2:ncol(X_bs)]
  X_ss_slopes = X_ss[, 2:ncol(X_ss)]
  
  # 3. Perform the multiplication
  df_s$offset_cs = pmax(pmin(as.numeric(X_cs_slopes %*% coefs_cs), 5),-5)
  df_s$offset_bs = pmax(pmin(as.numeric(X_bs_slopes %*% coefs_bs), 5),-5)
  df_s$offset_ss = pmax(pmin(as.numeric(X_ss_slopes %*% coefs_ss), 5),-5)
  
  # Modelling
  # 1. Define the marginal formulas
  f_list_tr_la = list(adopter_carshare ~ offset(offset_cs) + 1, 
                      adopter_bikeshare ~ offset(offset_bs) + 1, 
                      adopter_scootershare ~ offset(offset_ss) + 1)
  
  # 2. Fit the trivariate model
  fit_gjrm_probit_tr_la = gjrm(f_list_tr_la, data = df_s, model = "T", 
                               margins=c("probit","probit","probit"), copula="N")
  
  # Predictions
  # Recalibrated marginal predictions
  p1 = pnorm(fit_gjrm_probit_tr_la$coefficients[1] + df_s$offset_cs)
  p2 = pnorm(fit_gjrm_probit_tr_la$coefficients[2] + df_s$offset_bs)
  p3 = pnorm(fit_gjrm_probit_tr_la$coefficients[3] + df_s$offset_ss)
  
  # Compute AUC Scores
  results_kt_la$auc_cs[i] <- as.numeric(auc(df_s$adopter_carshare, as.numeric(p1), quiet = TRUE))
  results_kt_la$auc_bs[i] <- as.numeric(auc(df_s$adopter_bikeshare, as.numeric(p2), quiet = TRUE))
  results_kt_la$auc_ss[i] <- as.numeric(auc(df_s$adopter_scootershare, as.numeric(p3), quiet = TRUE))
  
  # Compute marginal Brier Scores
  results_kt_la$brier_cs[i] <- mean((p1 - df_s$adopter_carshare)^2)
  results_kt_la$brier_bs[i] <- mean((p2 - df_s$adopter_bikeshare)^2)
  results_kt_la$brier_ss[i] <- mean((p3 - df_s$adopter_scootershare)^2)
  
  # Recalibrated joint predictions (Eq 1, 2, and 3)
  # This returns the trivariate probability for each observation
  p_joint = sapply(1:nrow(df_s), function(i) {
    copula.prob(fit_gjrm_probit, y1=1, y2=1, y3=1, newdata=df_s[i, ])$p123
  })
  
  # Compare predicted joint vs observed joint & AUC scores
  results_kt_la$mean_joint_p[i] <- mean(p_joint)
  results_kt_la$obs_joint_p[i]  <- mean(obs_joint)
  results_kt_la$auc_joint[i] <- as.numeric(auc(obs_joint, p_joint, quiet = TRUE))
  
  # Compute joint Brier Scores
  results_kt_la$brier_joint[i] <- mean((p_joint - obs_joint)^2)
}
end_time <- Sys.time()
print(end_time - start_time)

auc_summary_kt_la <- t(apply(results_kt_la[, c("auc_cs", "auc_bs", "auc_ss","auc_joint", 
                                               "brier_cs", "brier_bs", "brier_ss", "brier_joint")], 2, calc_stats))
auc_summary_kt_la <- as.data.frame(auc_summary_kt_la)


#################### POOLED MODELS ####################
##### Vienna vs Lower Austria - pooled model
##### Null model
# 1. Define the marginal formulas
# Use a list of 3 equations
f_list_vi_la_null <- list(adopter_carshare ~ 1, 
                     adopter_bikeshare ~ 1, 
                     adopter_scootershare ~ 1,
                     ~1,
                     ~1,
                     ~1)

# 2. Fit the trivariate model
fit_gjrm_probit_vi_la_null <- gjrm(f_list_vi_la_null, data = vi_la, model = "T", 
                              margins=c("probit","probit","probit"), copula="N", Chol = TRUE)

# 3. Check results
summary(fit_gjrm_probit_vi_la_null)
ll_null_vi_la = logLik(fit_gjrm_probit_vi_la_null)
AIC(fit_gjrm_probit_vi_la_null)
BIC(fit_gjrm_probit_vi_la_null)

##### Full model
# 1. Define the marginal formulas
# Use a list of 3 equations
f_list_vi_la <- list(adopter_carshare ~ ((age + male + bachelor + hh_cars + income_cat
                                                    + pop_10k_density + mean_dist_nearest_stn_km)*studyarea), 
                 adopter_bikeshare ~ ((age + male + bachelor + employed 
                                                  + frequency_ownbike + frequency_ownscooter + wfh_frequent 
                                                 + cycleways_km_density + income_cat)*studyarea), 
                 adopter_scootershare ~ ((age + male + frequency_ownscooter 
                                                    + frequency_ownbike + wfh_frequent 
                                                    + bikeshare_stations_count  + income_cat )*studyarea),
                 ~studyarea,
                 ~studyarea,
                 ~studyarea)

# 2. Fit the trivariate model
fit_gjrm_probit_vi_la <- gjrm(f_list_vi_la, data = vi_la, model = "T", 
                              margins=c("probit","probit","probit"), copula="N", Chol = TRUE)

# 3. Check results
s_vi_la = summary(fit_gjrm_probit_vi_la)
ll_full_vi_la = logLik(fit_gjrm_probit_vi_la)
AIC(fit_gjrm_probit_vi_la)
BIC(fit_gjrm_probit_vi_la)

mcfadden_rho_vi_la = 1-(ll_full_vi_la/ll_null_vi_la)
print(mcfadden_rho_vi_la)

# Function to get thetas and standard errors per study area
get_rho_se <- function(model, newdata, eq_num) {
  # 1. Get prediction on link scale (z) and its SE
  pred <- predict(model, newdata = newdata, eq = eq_num, se.fit = TRUE)
  z <- pred$fit
  se_z <- pred$se.fit
  
  # 2. Transform z to rho (the correlation)
  rho <- tanh(z)
  
  # 3. Delta Method: SE(rho) = SE(z) * |d(tanh(z))/dz|
  # The derivative of tanh(z) is 1 - tanh(z)^2
  se_rho <- se_z * (1 - rho^2)
  
  return(data.frame(Rho = rho, SE = se_rho))
}

# 2. Apply to 3 dependence equations
car_bike   <- get_rho_se(fit_gjrm_probit_vi_la, vi_la, 4)
car_scoot  <- get_rho_se(fit_gjrm_probit_vi_la, vi_la, 5)
bike_scoot <- get_rho_se(fit_gjrm_probit_vi_la, vi_la, 6)

corr_vi_la = aggregate(cbind(car_bike$Rho, car_bike$SE, 
                             car_scoot$Rho, car_scoot$SE, 
                             bike_scoot$Rho, bike_scoot$SE) ~ studyarea, 
                       data = vi_la,
                       mean)

# store thetas in a dataframe
corr_vi_la = do.call(data.frame, corr_vi_la)
names(corr_vi_la) = c("studyarea","car_bike_rho", "car_bike_se", 
                      "car_scoot_rho", "car_scoot_se",
                      "bike_scoot_rho", "bike_scoot_se")

# Save theta table as flextable
ft_corr_vi_la <- flextable(corr_vi_la) %>%
  set_header_labels(
    studyarea = "Region",
    car_bike_rho = "Carshare - Bikeshare (rho)", 
    car_bike_se = "Carshare - Bikeshare (SE)", 
    car_scoot_rho = "Carshare - E-scootershare (rho)", 
    car_scoot_se = "Carshare - E-scootershare (SE)",
    bike_scoot_rho = "Bikeshare - E-scootershare (rho)", 
    bike_scoot_se = "Bikeshare - E-scootershare (SE)"
  ) %>%
  colformat_double(digits = 3) %>%
  fontsize(size = 10, part = "all") %>% 
  font(fontname = "Times New Roman", part = "all")  %>% 
  autofit()

cm <- c(
  "(Intercept)" = "Constant",
  "studyareaLower Austria" = "Region: Lower Austria",
  "studyareaToronto" = "Region: Toronto",
  "Equation1"  = "Carshare",
  "age"         = "Age",
  "male" = "Male [0/1]",
  "bachelor" = "Bachelor degree or higher [0/1]",
  "pop_10k_density" = "Population density (10,000 people/sqkm)",
  "hh_cars1" = "Number of household cars: 1",
  "hh_cars2" = "Number of household cars: 2",
  "hh_cars2+" = "Number of household cars: 3+",
  "wfh_frequent" = "Frequently works from home [0/1]",
  "employed" = "Employed [0/1]",
  "cycleways_km_density" = "Cycleways density (km/sqkm)",
  "mean_dist_nearest_stn_km" = "Mean distance to nearest transit station (km)",
  "frequency_ownbike2" = "Frequency of own bike use: Infrequent",
  "frequency_ownbike3" = "Frequency of own bike use: Frequent",
  "frequency_ownscooter2" = "Frequency of own e-scooter use: Infrequent",
  "frequency_ownscooter3" = "Frequency of own e-scooter use: Frequent",
  "income_catLow" = "Household income: Low",
  "income_catLow-medium" = "Household income: Low-medium",
  "income_catMedium-high" = "Household income: Medium-high",
  "income_catOther" = "Household income: Other",
  "bikeshare_stations_count" = "Number of bikeshare stations near home location"
)

ft_vi_la = modelsummary(fit_gjrm_probit_vi_la, shape = term ~ component + statistic, 
                        coef_rename = cm,
                        estimate = "{estimate} ({statistic})", 
                        statistic = "{stars}", 
                        stars = TRUE, include_reference = TRUE,
                        output="flextable") 

# Format flextable containing estimates
ft_vi_la <- ft_vi_la %>% 
  set_table_properties(width = 1.0, layout = "autofit") %>% 
  fontsize(size = 10, part = "all") %>% 
  font(fontname = "Times New Roman", part = "all") 

# Extract the correlations (theta)
# 1. Create a clean dataframe
theta_results_vi_la <- data.frame(
  Pair = c("Carshare - Bikeshare (1-2)", 
           "Carshare - Scootershare (1-3)", 
           "Bikeshare - Scootershare (2-3)"),
  
  # Point Estimates
  Estimate = c(mean(s_vi_la$theta12), mean(s_vi_la$theta13), mean(s_vi_la$theta23)),
  
  # Lower Confidence Bounds
  CI_Lower = c(mean(s_vi_la$CItheta12[,1]), mean(s_vi_la$CItheta13[,1]), mean(s_vi_la$CItheta23[,1])),
  
  # Upper Confidence Bounds
  CI_Upper = c(mean(s_vi_la$CItheta12[,2]), mean(s_vi_la$CItheta13[,2]), mean(s_vi_la$CItheta23[,2]))
)

# 2. Add a significance column
theta_results_vi_la$Significant <- ifelse(
  (theta_results_vi_la$CI_Lower > 0 | theta_results_vi_la$CI_Upper < 0), 
  "Yes", "No"
)

# Save theta table as flextable
ft_theta_vi_la <- flextable(theta_results_vi_la) %>%
  set_header_labels(
    Pair = "Pair",
    Estimate = "Correlation",
    CI_Lower = "95% CI Lower",
    CI_Upper = "95% CI Upper"
  ) %>%
  colformat_double(digits = 3) %>%
  fontsize(size = 10, part = "all") %>% 
  font(fontname = "Times New Roman", part = "all")  %>% 
  autofit()

# Get predictions based on pooled model on each dataset
vi_la_pred_vi = simulate_joint_model(vi, fit_gjrm_probit_vi_la, n_iter = 1, n_sample = nrow(vi)) 
vi_la_pred_la = simulate_joint_model(la, fit_gjrm_probit_vi_la, n_iter = 1, n_sample = nrow(la)) 

vi_la_pred_vi_summary <- as.data.frame(t(apply(vi_la_pred_vi[, c("auc_cs", "auc_bs", "auc_ss","auc_joint", 
                                                     "brier_cs", "brier_bs", "brier_ss", "brier_joint")], 2, calc_stats)))
vi_la_pred_la_summary <- as.data.frame(t(apply(vi_la_pred_la[, c("auc_cs", "auc_bs", "auc_ss","auc_joint", 
                                                                 "brier_cs", "brier_bs", "brier_ss", "brier_joint")], 2, calc_stats)))
# Convert index to a column
vi_la_pred_vi_summary <- vi_la_pred_vi_summary %>%
  rownames_to_column(var = "Metric")
vi_la_pred_la_summary <- vi_la_pred_la_summary %>%
  rownames_to_column(var = "Metric")

# Save prediction tables as flextable
ft_vi_la_pred_vi <- flextable(vi_la_pred_vi_summary) %>%
  set_header_labels( values = c(
    "Metric",
    "Mean",
    "95% CI Lower",
    "95% CI Upper")
  ) %>%
  colformat_double(digits = 3) %>%
  fontsize(size = 10, part = "all") %>% 
  font(fontname = "Times New Roman", part = "all") %>% 
  autofit()

# Save prediction tables as flextable
ft_vi_la_pred_la <- flextable(vi_la_pred_la_summary) %>%
  set_header_labels( values = c(
    "Metric",
    "Mean",
    "95% CI Lower",
    "95% CI Upper")
  ) %>%
  colformat_double(digits = 3) %>%
  fontsize(size = 10, part = "all") %>% 
  font(fontname = "Times New Roman", part = "all") %>% 
  autofit()

# Save tables to word document
doc_vi_la <- read_docx() %>%
  body_add_flextable(value = ft_vi_la) %>%
  body_add_par(value = "") %>%
  body_add_flextable(value = ft_theta_vi_la) %>%
  body_add_par(value = "") %>%
  body_add_flextable(value = ft_corr_vi_la) %>%
  body_add_par(value = "") %>%
  body_add_flextable(value = ft_vi_la_pred_vi) %>%
  body_add_par(value = "") %>%
  body_add_flextable(value = ft_vi_la_pred_la) %>%
  body_end_section_landscape() %>%
  print(target = "Pooled model results - Vienna LA.docx")  


##### Vienna vs Toronto - pooled model
##### Null model
# 1. Define the marginal formulas
# We use a list of 3 equations
f_list_vi_to_null <- list(adopter_carshare ~ 1, 
                          adopter_bikeshare ~ 1, 
                          adopter_scootershare ~ 1,
                          ~1,
                          ~1,
                          ~1)

# 2. Fit the trivariate model
fit_gjrm_probit_vi_to_null <- gjrm(f_list_vi_to_null, data = vi_to, model = "T", 
                                   margins=c("probit","probit","probit"), copula="N", Chol = TRUE)

# 3. Check results
summary(fit_gjrm_probit_vi_to_null)
ll_null_vi_to = logLik(fit_gjrm_probit_vi_to_null)

##### Full model
# 1. Define the marginal formulas
# Use a list of 3 equations
f_list_vi_to <- list(adopter_carshare ~ ((age + male + hh_cars
                                          + mean_dist_nearest_stn_km)*studyarea), 
                     adopter_bikeshare ~ ((age + male + bachelor + employed 
                                           + frequency_ownbike + frequency_owncar + wfh_frequent 
                                           + cycleways_km_density + bikeshare_stations_count)*studyarea), 
                     adopter_scootershare ~ ((age + male + frequency_ownscooter 
                                              + frequency_ownbike + wfh_frequent + cycleways_km_density
                                              + bikeshare_stations_count  + mean_dist_nearest_stn_km )*studyarea),
                     ~studyarea,
                     ~studyarea,
                     ~studyarea)

# 2. Fit the trivariate model
fit_gjrm_probit_vi_to <- gjrm(f_list_vi_to, data = vi_to, model = "T", 
                              margins=c("probit","probit","probit"), copula="N", Chol = TRUE)

# 3. Check results
s_vi_to = summary(fit_gjrm_probit_vi_to)
ll_full_vi_to = logLik(fit_gjrm_probit_vi_to)
AIC(fit_gjrm_probit_vi_to)
BIC(fit_gjrm_probit_vi_to)

mcfadden_rho_vi_to = 1-(ll_full_vi_to/ll_null_vi_to)
print(mcfadden_rho_vi_to)

# 2. Apply to 3 dependence equations
car_bike_to   <- get_rho_se(fit_gjrm_probit_vi_to, vi_to, 4)
car_scoot_to  <- get_rho_se(fit_gjrm_probit_vi_to, vi_to, 5)
bike_scoot_to <- get_rho_se(fit_gjrm_probit_vi_to, vi_to, 6)

corr_vi_to = aggregate(cbind(car_bike_to$Rho, car_bike_to$SE, 
                             car_scoot_to$Rho, car_scoot_to$SE, 
                             bike_scoot_to$Rho, bike_scoot_to$SE) ~ studyarea, 
                       data = vi_to,
                       mean)

# store thetas in a dataframe
corr_vi_to = do.call(data.frame, corr_vi_to)
names(corr_vi_to) = c("studyarea","car_bike_rho", "car_bike_se", 
                      "car_scoot_rho", "car_scoot_se",
                      "bike_scoot_rho", "bike_scoot_se")

# Save theta table as flextable
ft_corr_vi_to <- flextable(corr_vi_to) %>%
  set_header_labels(
    studyarea = "Region",
    car_bike_rho = "Carshare - Bikeshare (rho)", 
    car_bike_se = "Carshare - Bikeshare (SE)", 
    car_scoot_rho = "Carshare - E-scootershare (rho)", 
    car_scoot_se = "Carshare - E-scootershare (SE)",
    bike_scoot_rho = "Bikeshare - E-scootershare (rho)", 
    bike_scoot_se = "Bikeshare - E-scootershare (SE)"
  ) %>%
  colformat_double(digits = 3) %>%
  fontsize(size = 10, part = "all") %>% 
  font(fontname = "Times New Roman", part = "all")  %>% 
  autofit()

ft_vi_to = modelsummary(fit_gjrm_probit_vi_to, shape = term ~ component + statistic, 
                        coef_rename = cm,
                        estimate = "{estimate} ({statistic})", 
                        statistic = "{stars}", 
                        stars = TRUE, include_reference = TRUE,
                        output="flextable") 

# Format flextable containing estimates
ft_vi_to <- ft_vi_to %>% 
  set_table_properties(width = 1.0, layout = "autofit") %>% 
  fontsize(size = 10, part = "all") %>% 
  font(fontname = "Times New Roman", part = "all") 

# Extract the correlations (theta)
# 1. Create a clean dataframe
theta_results_vi_to <- data.frame(
  Pair = c("Carshare - Bikeshare (1-2)", 
           "Carshare - Scootershare (1-3)", 
           "Bikeshare - Scootershare (2-3)"),
  
  # Point Estimates
  Estimate = c(mean(s_vi_to$theta12), mean(s_vi_to$theta13), mean(s_vi_to$theta23)),
  
  # Lower Confidence Bounds
  CI_Lower = c(mean(s_vi_to$CItheta12[,1]), mean(s_vi_to$CItheta13[,1]), mean(s_vi_to$CItheta23[,1])),
  
  # Upper Confidence Bounds
  CI_Upper = c(mean(s_vi_to$CItheta12[,2]), mean(s_vi_to$CItheta13[,2]), mean(s_vi_to$CItheta23[,2]))
)

# 2. Add a significance column
theta_results_vi_to$Significant <- ifelse(
  (theta_results_vi_to$CI_Lower > 0 | theta_results_vi_to$CI_Upper < 0), 
  "Yes", "No"
)

# Save theta table as flextable
ft_theta_vi_to <- flextable(theta_results_vi_to) %>%
  set_header_labels(
    Pair = "Pair",
    Estimate = "Correlation",
    CI_Lower = "95% CI Lower",
    CI_Upper = "95% CI Upper"
  ) %>%
  colformat_double(digits = 3) %>%
  fontsize(size = 10, part = "all") %>% 
  font(fontname = "Times New Roman", part = "all")  %>% 
  autofit()

# Get predictions based on pooled model on each dataset
vi_to_pred_vi = simulate_joint_model(vi, fit_gjrm_probit_vi_to, n_iter = 1, n_sample = nrow(vi)) 
vi_to_pred_to = simulate_joint_model(to, fit_gjrm_probit_vi_to, n_iter = 1, n_sample = nrow(to)) 

vi_to_pred_vi_summary <- as.data.frame(t(apply(vi_to_pred_vi[, c("auc_cs", "auc_bs", "auc_ss","auc_joint", 
                                                                 "brier_cs", "brier_bs", "brier_ss", "brier_joint")], 2, calc_stats)))
vi_to_pred_to_summary <- as.data.frame(t(apply(vi_to_pred_to[, c("auc_cs", "auc_bs", "auc_ss","auc_joint", 
                                                                 "brier_cs", "brier_bs", "brier_ss", "brier_joint")], 2, calc_stats)))

vi_to_pred_vi_summary <- vi_to_pred_vi_summary %>%
  rownames_to_column(var = "Metric")
vi_to_pred_to_summary <- vi_to_pred_to_summary %>%
  rownames_to_column(var = "Metric")

# Save prediction tables as flextable
ft_vi_to_pred_vi <- flextable(vi_to_pred_vi_summary) %>%
  set_header_labels( values = c(
    "Metric",
    "Mean",
    "95% CI Lower",
    "95% CI Upper")
  ) %>%
  colformat_double(digits = 3) %>%
  fontsize(size = 10, part = "all") %>% 
  font(fontname = "Times New Roman", part = "all") %>% 
  autofit()

# Save prediction tables as flextable
ft_vi_to_pred_to <- flextable(vi_to_pred_to_summary) %>%
  set_header_labels( values = c(
    "Metric",
    "Mean",
    "95% CI Lower",
    "95% CI Upper")
  ) %>%
  colformat_double(digits = 3) %>%
  fontsize(size = 10, part = "all") %>% 
  font(fontname = "Times New Roman", part = "all") %>% 
  autofit()

# Save tables to word document
doc_vi_to <- read_docx() %>%
  body_add_flextable(value = ft_vi_to) %>%
  body_add_par(value = "") %>%
  body_add_flextable(value = ft_theta_vi_to) %>%
  body_add_par(value = "") %>%
  body_add_flextable(value = ft_corr_vi_to) %>%
  body_add_par(value = "") %>%
  body_add_flextable(value = ft_vi_to_pred_vi) %>%
  body_add_par(value = "") %>%
  body_add_flextable(value = ft_vi_to_pred_to) %>%
  body_end_section_landscape() %>%
  print(target = "Pooled model results - Vienna Toronto.docx") 


