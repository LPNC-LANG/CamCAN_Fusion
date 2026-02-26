################################################################################
# Written by Clément Guichet, PhD Student
# LPNC - CNRS UMR 5105
# 2025

################################################################################
library(tidyverse)
library(rio)
library(mgcv)
library(ggpubr)
library(dplyr)
library(ggseg)
library(ggsegGlasser)

rm(list = ls())
setwd("E:/Research_Projects/CamCAN_Fusion/output/")

# Load the atlas
HCP_composition <- rio::import("../data/atlas/Glasser360_RSN_composition.csv")
# Load demographics
demo <- rio::import("../data/processed_cognitive/analysis_GSP_cog_data.csv")[-c(1, 3, 19)]


# FUNCTIONS -----
partialRsq <- function(fullmodel, redmodel) {
  sse.full <- sum((fullmodel$y - fullmodel$fitted.values)^2)
  sse.red <- sum((redmodel$y - redmodel$fitted.values)^2)
  partialRsq <- (sse.red - sse.full) / sse.red
  return(partialRsq)
}
fit_gam <- function(i, ignore_no_first_col, dataset) {
  # Full model
  mod_energy <- mgcv::gam(
    dataset[, ignore_no_first_col + i] ~ s(Age_Cog, k = 3) +
      scale(hand) + gender_code + scale(tiv_cubicmm) + scale(FD), 
    data = dataset,
    method = "REML"
  )
  
  # Reduced model
  mod_energy_reduced <- mgcv::gam(
    dataset[, ignore_no_first_col + i] ~
      scale(hand) + gender_code + scale(tiv_cubicmm) + scale(FD), 
    data = dataset,
    method = "REML"
  )
  
  # Extract F and p-values for the smooth term
  model_summary <<- summary(mod_energy)
  f_value <- model_summary$s.table[1, "F"] # F-statistic for smooth term
  edf <- model_summary$s.table[1, "edf"] # Effective degrees of freedom for smooth term
  p_value <- model_summary$s.table[1, "p-value"] # p-value for smooth term
  partial_r2 <- partialRsq(mod_energy, mod_energy_reduced)
  
  results <<- rbind(
    results,
    data.frame(
      element = colnames(dataset)[ignore_no_first_col + i],
      F_value = f_value,
      edf = edf,
      P_value = p_value,
      partial_R2 = partial_r2,
      stringsAsFactors = FALSE
    )
  )
}

plot_energy <- function(i, model, ignore_no_first_col, dataset, add.intercept = TRUE) {
  model <- mod_energy
  df <- model$model
  mod.intercept <- model$coefficients["(Intercept)"]
  pterms <- predict(model, type = "terms", se.fit = TRUE)
  
  if (add.intercept == TRUE) {
    pterms.fit <- pterms$fit + mod.intercept
  } else {
    pterms.fit <- pterms$fit
  }
  pterms.sefit <- pterms$se.fit
  
  colnames(pterms.fit) <- gsub(x = colnames(pterms.fit), pattern = "s\\(", replacement = "") %>%
    gsub(pattern = "\\)", replacement = "")
  colnames(pterms.sefit) <- gsub(x = colnames(pterms.sefit), pattern = "s\\(", replacement = "") %>%
    gsub(pattern = "\\)", replacement = "")
  
  pterms.df <- data.frame(pterms.fit) %>%
    dplyr::select(Age_Cog) %>%
    plyr::rename(c("Age_Cog" = "fit")) %>%
    cbind(data.frame(pterms.sefit) %>%
            dplyr::select(Age_Cog) %>%
            plyr::rename(c("Age_Cog" = "se.fit"))) %>%
    mutate(
      upr = fit + 1.96 * se.fit,
      lwr = fit - 1.96 * se.fit
    )
  
  partial.residuals <- data.frame(pterms.fit) %>%
    mutate(across(.cols = everything(), .fns = function(x) {
      x + resid(model)
    })) %>%
    cbind(rawdata = df[, "Age_Cog"])
  
  plot.df <- cbind(partial.residuals, pterms.df)
  
  # Check the sign of the trajectory
  save_sign <- plot.df %>% arrange(rawdata)
  
  if (min(plot.df$fit) < 0){
    save_sign$fit_positive = plot.df$fit + min(plot.df$fit)
  } else {
      save_sign$fit_positive = plot.df$fit
  }
  
  if((save_sign$fit_positive[dim(save_sign)[1]] - save_sign$fit_positive[1]) < 0){
    sign[[i]] <<- -1
  } else {sign[[i]] <<- 1}
  
  
  
  # default plot
  ggplot(plot.df, aes(x = rawdata, y = fit)) +
    geom_hline(yintercept = 0, lty = "dashed") +
    geom_point(size = 2, colour = "gray56") +
    geom_ribbon(aes(x = rawdata, y = fit, ymin = lwr, ymax = upr), inherit.aes = FALSE, alpha = .5) +
    geom_line(aes(x = rawdata, y = fit), inherit.aes = FALSE) +
    xlab("Age (in years)") +
    ylab(paste0(colnames(dataset)[ignore_no_first_col + i], "\n (a.u.)")) +
    scale_x_continuous(breaks = seq(20, 90, 10)) +
    scale_y_continuous(breaks = round(
      seq(
        min(plot.df$fit), max(plot.df$fit),
        (max(plot.df$fit) - min(plot.df$fit)) / 3
      ),
      digits = 3
    )) +
    theme_pubr(base_size = 14)
}
plot_energy_derv <- function(i, model, this_font_size = 12) {
  
  # get model derivatives
  derv <- gratia::derivatives(model, interval = "confidence", unconditional = F, order = 2L, eps = .1) # from gratia. "confidence" for point-wise intervals
  
  # add significance variable (true or false)
  derv <- derv %>%
    mutate(sig = !(0 > .lower_ci & 0 < .upper_ci)) # derivative is sig if the lower CI is not < 0 while the upper CI is > 0 (i.e., when the CI does not include 0)
  # new variable with only significant derivatives (non-sig. ones are set to 0)
  derv$sig_deriv <- derv$.derivative * derv$sig
  
  # print changes range if significant
  if (all(derv$sig_deriv == 0)) {
    cat(sprintf("\n No significant change in G%s \n", i))
  } else {
    cat(sprintf("\nSig change: %1.2f - %1.2f\n", min(derv$Age_Cog[derv$sig == T]), max(derv$Age_Cog[derv$sig == T])))
  }
  
  # plot change
  derv[derv == 0] <- NA
  age_of_inflection[[i]] <<- derv[,c("Age_Cog", "sig_deriv")] %>% na.omit() %>% arrange(desc(abs(sig_deriv))) %>% .[1,1]
  
  
  # get model derivatives
  derv <- gratia::derivatives(model, interval = "confidence", unconditional = F, order = 1L, eps = 1) # from gratia. "confidence" for point-wise intervals
  
  # add significance variable (true or false)
  derv <- derv %>%
    mutate(sig = !(0 > .lower_ci & 0 < .upper_ci)) # derivative is sig if the lower CI is not < 0 while the upper CI is > 0 (i.e., when the CI does not include 0)
  # new variable with only significant derivatives (non-sig. ones are set to 0)
  derv$sig_deriv <- derv$.derivative * derv$sig
  
  # print changes range if significant
  if (all(derv$sig_deriv == 0)) {
    cat(sprintf("\n No significant change in G%s \n", i))
  } else {
    cat(sprintf("\nSig change: %1.2f - %1.2f\n", min(derv$Age_Cog[derv$sig == T]), max(derv$Age_Cog[derv$sig == T])))
  }
  
  # plot change
  derv[derv == 0] <- NA
  derv_save[[i]] <<- derv[,c("Age_Cog", "sig_deriv")] %>% na.omit()
  age_of_onset[[i]] <<- derv[,c("Age_Cog", "sig_deriv")] %>% na.omit() %>% .[1,1]
  
  
  check_ushape <- derv %>% filter(sig == TRUE)
  for (j in 2:(length(check_ushape$sig_deriv) - 1)) {
    # Check if the derivative changes sign (i.e., from positive to negative or negative to positive)
    if (check_ushape$sig_deriv[j-1] > 0 && check_ushape$sig_deriv[j] < 0){
      print("Inverted U-shape detected")
      ushape[[i]] <<- "inv_u"
      break
    } else if (check_ushape$sig_deriv[j-1] < 0 && check_ushape$sig_deriv[j] > 0) {
      print("U-shape detected")
      ushape[[i]] <<- "u"
      break
    } else {ushape[[i]] <<- "none"}
  }
  
  
  d <- ggplot(data = derv) +
    geom_tile(aes(x = Age_Cog, y = .5, fill = sig_deriv)) +
    scale_fill_gradient(
      low = "darkblue", high = "darkorange", na.value = "white",
      limits = c(min(derv$sig_deriv), max(derv$sig_deriv))
    )
  
  d +
    coord_cartesian(xlim = c(18, 90)) +
    labs(x = "", fill = "") +
    scale_x_continuous(breaks = seq(20, 90, 10)) +
    theme(
      axis.title.y = element_blank(),
      axis.title.x = element_blank(),
      axis.text.y = element_blank(),
      axis.text.x = element_text(size = this_font_size),
      axis.line = element_blank(),
      axis.ticks.y = element_blank(),
      text = element_text(size = this_font_size),
      legend.text = element_text(size = this_font_size),
      legend.title = element_text(size = this_font_size),
      axis.title = element_text(size = this_font_size),
      legend.key.width = unit(1, "cm"),
      legend.position = "right",
      plot.margin = unit(c(0, 0, 0.5, 0), "cm"), # Top, left,Bottom, right
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_blank(),
      axis.line.x = element_line(colour = "black", size = 1.5),
      axis.line.y = element_line(colour = "black", size = 1.5),
      axis.ticks.length = unit(.25, "cm"),
      axis.text = element_text(size = 50)
    ) +
    guides(fill = guide_colorbar(
      ticks = T,
      ticks.linewidth = 1,
      ticks.colour = "black",
      draw.ulim = T,
      frame.colour = "black",
      frame.linetype = 1,
      frame.linewidth = 1,
      reverse = T,
      direction = "horizontal",
      title.position = "top"
    )) +
    geom_rect(aes(ymin = 0, ymax = 1, xmin = min(Age_Cog), xmax = max(Age_Cog)), color = "black", fill = "white", alpha = 0)
  
}
main_plotting_function <- function(i, ignore_no_first_col, dataset, save_dir, save_label) {
  network_name <- colnames(dataset)[ignore_no_first_col + i]
  print(network_name)
  
  # Full model
  mod_energy <<- mgcv::gam(
    dataset[, ignore_no_first_col + i] ~ s(Age_Cog, k = 3) +
      scale(hand) + gender_code + scale(tiv_cubicmm) + scale(FD), 
    data = dataset,
    method = "REML"
  )
  print(summary(mod_energy))
  
  pterms <- predict(mod_energy, type = "terms", se.fit = TRUE)$fit + mod_energy$coefficients["(Intercept)"]
  fitted_df[[i]] <<- pterms[, "s(Age_Cog)"]
  
  # Plot residuals
  resid_plot <- plot_energy(i, model = mod_energy, ignore_no_first_col = ignore_no_first_col, dataset = dataset, add.intercept = TRUE)
  print(resid_plot)
  
  # Plot derivatives
  dev_plot <- plot_energy_derv(i, model = mod_energy)
  print(dev_plot)
  
  final_plot <- cowplot::plot_grid(
    rel_heights = c(12, 2),
    plotlist = list(resid_plot, dev_plot),
    align = "v", axis = "lr", ncol = 1
  )
  
  ggsave(
    plot = final_plot,
    filename = paste0(
      "./",save_dir,"/",
      colnames(dataset[ignore_no_first_col + i]), "_",
      save_label, "_GAM.pdf"
    ),
    device = "pdf",
    width = 320, height = 290,
    units = "mm"
  )
}

# Harmonic diversity -----
harmonic_diversity <- rio::import("./nigsp_summary/harmonic_diversity.csv")[,-1] %>% 
  mutate(Subject = substring(Subject, 5),
         Entropy = gsub("\\[", "", Entropy),
         Entropy = as.numeric(gsub("\\]", "", Entropy)))
colnames(harmonic_diversity) <- c("Observations", "Entropy")

final_harmonic_diversity <- merge(demo, harmonic_diversity, by = "Observations")

mod <- mgcv::gam(as.numeric(Entropy)~s(Age_Cog, k = 3) +
                   scale(hand) + gender_code + scale(tiv_cubicmm) + scale(FD),
                 method = "REML", data = final_harmonic_diversity)
summary(mod)
gratia::draw(mod)

results <- data.frame(
  element = character(),
  F_value = numeric(),
  edf = numeric(),
  P_value = numeric(),
  partial_R2 = numeric(),
  stringsAsFactors = FALSE
)

lapply(X = seq(dim(final_harmonic_diversity)[2] - 16), FUN = fit_gam, ignore_no_first_col = 16, dataset = final_harmonic_diversity)
results["P_value (FDR)"] <- p.adjust(results[, 4], method = "fdr")
results <- results %>% dplyr::filter(results$`P_value (FDR)` < .05)

new_df <- cbind(
  final_harmonic_diversity[, 1:16],
  final_harmonic_diversity %>% dplyr::select(any_of(results$element))
)

sign <- list() # for the sign of the trajectory
ushape <- list()
fitted_df <- list()
derv_save <- list()
age_of_onset <- list() # for the onset of the 1st_deriv
age_of_inflection <- list() # for the max of the 2nd_derv
main_plotting_function(i = 1, ignore_no_first_col = 16, dataset = new_df, save_dir = "GAM", save_label = "harmonic_")

fitted_df_harmonic_diversity <- fitted_df[[1]]
derv_save_harmonic_diversity <- derv_save[[1]]


# Binned harmonic diversity ----
step = 10
all_res <- list()
for (harm in seq(step,360,step)){
  print(harm)
  harmonic_diversity <- rio::import(paste0("./nigsp_summary/harmonic_diversity_binned/harmonic_diversity_", harm, "_", step, ".csv"))[,-1]
  all_res[[as.character(harm)]] <- harmonic_diversity$Entropy
}
final_harmonic_diversity_binned <- bind_cols(all_res) %>% cbind(final_harmonic_diversity, .)


# Visualizing the age effect of the first 10 harmonic bin for harmonic diversity 
mod <- mgcv::gam(final_harmonic_diversity_binned$`10`~s(Age_Cog, k = 3) +
                   scale(hand) + gender_code + scale(tiv_cubicmm) + scale(FD),
                 method = "REML", data = final_harmonic_diversity_binned)
summary(mod)
gratia::draw(mod)

# Fit GAM to each region SDI across the lifespan
results <- data.frame(
  element = character(),
  F_value = numeric(),
  edf = numeric(),
  P_value = numeric(),
  partial_R2 = numeric(),
  stringsAsFactors = FALSE
)

lapply(X = seq(dim(final_harmonic_diversity_binned)[2] - 17), FUN = fit_gam, ignore_no_first_col = 17, dataset = final_harmonic_diversity_binned)
results["P_value (FDR)"] <- p.adjust(results[, 4], method = "fdr")
results <- results %>% dplyr::filter(results$`P_value (FDR)` < .05,
                                     results$partial_R2>.01)

# Plot only the elements which are significant after FDR correction
new_df <- cbind(
  final_harmonic_diversity_binned[, 1:17],
  final_harmonic_diversity_binned %>% dplyr::select(any_of(results$element))
)

sign <- list() # for the sign of the trajectory
ushape <- list()
fitted_df <- list()
derv_save <- list()
age_of_onset <- list() # for the onset of the 1st_deriv
age_of_inflection <- list() # for the max of the 2nd_derv
lapply(
  X = seq(dim(results)[1]),
  FUN = main_plotting_function,
  ignore_no_first_col = 17,
  dataset = new_df,
  save_dir = "harmonic_diversity_binned",
  save_label = paste0("harmonic_diversity_binned_", step)
)

sign_unlisted <- do.call(rbind, sign) %>% as.data.frame()
ushape_unlisted <- do.call(rbind, ushape) %>% as.data.frame()
age_of_onset_unlisted <- do.call(rbind, age_of_onset) %>% as.data.frame()
age_of_inflection_unlisted <- do.call(rbind, age_of_inflection) %>% as.data.frame()
sign_results <- results %>% cbind(., V1 = sign_unlisted$V1, V2 = ushape_unlisted$V1, Age_onset = age_of_onset_unlisted$Age_Cog, Age_inflection = age_of_inflection_unlisted$Age_Cog) %>%
  mutate(signed_partial_R2 = partial_R2*V1) %>% arrange(desc(partial_R2))


# Temporal diversity ----
temporal_diversity <- rio::import("./nigsp_summary/temporal_diversity.csv")[,-1] %>% 
  mutate(Subject = substring(Subject, 5),
         Entropy = gsub("\\[", "", Entropy),
         Entropy = as.numeric(gsub("\\]", "", Entropy)))
colnames(temporal_diversity) <- c("Observations", "Entropy")

final_temporal_diversity <- merge(demo, temporal_diversity, by = "Observations")

mod <- mgcv::gam(as.numeric(Entropy)~s(Age_Cog, k = 3) +
                   scale(hand) + gender_code + scale(tiv_cubicmm) + scale(FD),
                 method = "REML", data = final_temporal_diversity)
summary(mod)
gratia::draw(mod)

results <- data.frame(
  element = character(),
  F_value = numeric(),
  edf = numeric(),
  P_value = numeric(),
  partial_R2 = numeric(),
  stringsAsFactors = FALSE
)

lapply(X = seq(dim(final_temporal_diversity)[2] - 16), FUN = fit_gam, ignore_no_first_col = 16, dataset = final_temporal_diversity)
results["P_value (FDR)"] <- p.adjust(results[, 4], method = "fdr")
results <- results %>% dplyr::filter(results$`P_value (FDR)` < .05)

new_df <- cbind(
  final_temporal_diversity[, 1:16],
  final_temporal_diversity %>% dplyr::select(any_of(results$element))
)

sign <- list() # for the sign of the trajectory
ushape <- list()
fitted_df <- list()
derv_save <- list()
age_of_onset <- list() # for the onset of the 1st_deriv
age_of_inflection <- list() # for the max of the 2nd_derv
main_plotting_function(i = 1, ignore_no_first_col = 16, dataset = new_df, save_dir = "GAM", save_label = "temporal_")

fitted_df_temporal_diversity <- fitted_df[[1]]
derv_save_temporal_diversity <- derv_save[[1]]


# Median cutoff -----
cutoff <- rio::import("./nigsp_summary/median_cutoff.csv")[,-1] %>%
  mutate(Subject = substring(Subject, 5))
colnames(cutoff) <- c("Observations", "cutoff")

final_cutoff <- merge(demo, cutoff, by = "Observations")
hist(final_cutoff$cutoff)

mod <- mgcv::gam(cutoff~s(Age_Cog, k = 3) +
                   scale(hand) + gender_code + scale(tiv_cubicmm) + scale(FD),
                 method = "REML", data = final_cutoff)
summary(mod)
gratia::draw(mod)

results <- data.frame(
  element = character(),
  F_value = numeric(),
  edf = numeric(),
  P_value = numeric(),
  partial_R2 = numeric(),
  stringsAsFactors = FALSE
)

lapply(X = seq(dim(final_cutoff)[2] - 16), FUN = fit_gam, ignore_no_first_col = 16, dataset = final_cutoff)
results["P_value (FDR)"] <- p.adjust(results[, 4], method = "fdr")
results <- results %>% dplyr::filter(results$`P_value (FDR)` < .05)

new_df <- cbind(
  final_cutoff[, 1:16],
  final_cutoff %>% dplyr::select(any_of(results$element))
)

sign <- list() # for the sign of the trajectory
ushape <- list()
fitted_df <- list()
derv_save <- list()
age_of_onset <- list() # for the onset of the 1st_deriv
age_of_inflection <- list() # for the max of the 2nd_derv
main_plotting_function(i = 1, ignore_no_first_col = 16, dataset = new_df, save_dir = "GAM", save_label = "")

fitted_df_cutoff <- fitted_df[[1]]
derv_save_cutoff <- derv_save[[1]]



# Plot Harmonic & Temporal diversity ----
df_plot <- cbind(Age_Cog = final_harmonic_diversity$Age_Cog, 
                 entropy = scale(fitted_df_harmonic_diversity),
                 entropy_time = scale(fitted_df_temporal_diversity)
                 # cutoff = scale(fitted_df_cutoff)
                 ) %>% as_tibble()
df_plot %>%
  pivot_longer(c(V2, V3,
               # V4, 
  ),
               names_to = "metrics", values_to = "value") %>%
  group_by(metrics) %>%
  ggplot(aes(Age_Cog, value, color = metrics)) +
  geom_hline(yintercept = 0, color = "black", linewidth = 1) +
  geom_jitter(height = 0.05, alpha = 0.2, size = 3) +
  geom_smooth(linewidth = 2.5, method = "gam", formula = y ~ s(x, k = 3), alpha = .5) +
  scale_x_continuous(breaks = c(18, seq(30, 80, 10), 88)) +
  coord_cartesian(ylim = c(min(df_plot[,2:3]), max(df_plot[,2:3]) * 1.2),
                  xlim = c(18, 88)) +
  scale_color_manual(
    values = c("darkorange",
               "red",
               "#08519C")
  ) +
  theme_pubr(base_size = 16,
             legend = "none") +
  labs(
    x = "Age (years)", 
    y = "Predicted values (a.u.)"
  ) + 
  annotate(
    "text", x = 25, y = -2,
    label = "Harmonic diversity",
    fontface = "bold",
    hjust = 0, vjust = 0,
    size = 5, color = "darkorange"
  ) +
  annotate(
    "text", x = 25, y = 1.25,
    label = "Temporal diversity",
    fontface = "bold",
    hjust = 0, vjust = 0,
    size = 5, color = "red"
  ) +
  # annotate(
  #   "text", x = 45, y = 1.9,
  #   label = "Cut-off frequency",
  #   fontface = "bold",
  #   hjust = 0, vjust = 0,
  #   size = 5, color = "#08519C"
  # ) +
  geom_segment(aes(x = derv_save_harmonic_diversity$Age_Cog[1], xend = derv_save_harmonic_diversity$Age_Cog[nrow(derv_save_harmonic_diversity)], y = max(df_plot[,2:3]) * 1.25, yend = max(df_plot[,2:3]) * 1.25), 
               color = "darkorange", size = 2) +
  geom_segment(aes(x = derv_save_temporal_diversity$Age_Cog[1], xend = derv_save_temporal_diversity$Age_Cog[nrow(derv_save_temporal_diversity)], y = max(df_plot[,2:3]) * 1.2, yend = max(df_plot[,2:3]) * 1.2), 
               color = "red", size = 2)
  # geom_segment(aes(x = derv_save_cutoff$Age_Cog[1], xend = derv_save_cutoff$Age_Cog[nrow(derv_save_cutoff)], y = max(df_plot[,2:3]) * 1.15, yend = max(df_plot[,2:3]) * 1.15), 
               # color = "#08519C", size = 2)


# Plot Eigenvec -----
# Load the harmonic components for each subject
eigenvec <- rio::import("./nigsp_summary/eigenvec_aligned.csv")[-1,-1] %>%
  dplyr::mutate(V2 = substring(V2, 5))
colnames(eigenvec) <- c("Observations", rep(HCP_composition$Region,times = 5))

final_eigenvec_df <- merge(demo, eigenvec, by = "Observations")

library(ggseg)
library(ggsegGlasser)

for (k in seq(0,3)){
  start_col = 17 + 359*k + k
  end_col = 359 + start_col
  print(k)
  print(start_col)
  print(end_col)
  
  plot_k <- final_eigenvec_df %>%
    # dplyr::filter(Age_Cog < 54) %>%
    # dplyr::filter(Age_Cog >= 54) %>%
    .[, c(start_col:end_col)]
  
  colnames(plot_k) <- HCP_composition$Region
  
  new_plot_k <- plot_k %>% 
    colMeans() %>%
    as.data.frame() %>% 
    rownames_to_column() %>% 
    mutate(new_label = gsub("\\.", "-", rowname))
  
  colnames(new_plot_k) <- c("old_label", "k", "new_label")
  
  # Prepare the atlas
  atlas <- ggsegGlasser::glasser %>%
    as.data.frame() %>%
    mutate(new_label = substring(label, 4)) %>%
    left_join(., new_plot_k, by = "new_label") %>%
    as_brain_atlas() %>%
    as_tibble()
  
  
  # Define the custom breaks for the color scale based on the step size
  step_size <- 0.05
  min_value <- -0.05
  max_value <- 0.05
  breaks_seq <- seq(min_value, max_value, by = (max_value-min_value)/2)
  
  if (k > 0){
    ggobj <- ggplot() +
    geom_brain(
      atlas = atlas,
      mapping = aes(fill = k*10),
      position = position_brain(hemi ~ side),
      color = "black",
      size = 0.25,
      show.legend = T
    ) +
    theme_void() +
    labs(title = paste0("Structural Harmonic n° ", k + 1)) +
    scale_fill_distiller(palette = "RdBu", breaks = round(breaks_seq,2), 
                         # limits = c(min_value, max_value)
                         )
  
    print(ggobj)
  } else {
    ggobj <- ggplot() +
      geom_brain(
        atlas = atlas,
        mapping = aes(fill = k*10),
        position = position_brain(hemi ~ side),
        color = "black",
        size = 0.25,
        show.legend = T
      ) +
      theme_void() +
      labs(title = paste0("Structural Harmonic n° ", k + 1)) +
      scale_fill_distiller(palette = "RdBu", breaks = round(breaks_seq,2), 
                           limits = c(min_value, max_value)
      )
    
    print(ggobj)
  }
  

  label = "all_subject"
  # label = "younger"
  # label = "older"
  ggsave(paste0("./nigsp_summary/plots/structural_harmonics_k", k + 1, label, ".png"))
}

# Plot first 10 Harmonics in the space domain ----
integrative_10_harmonics <- rio::import("./nigsp_summary/integrative_10_harmonics.csv")[-1,-1] %>% 
  dplyr::mutate(V2 = substring(V2, 5))
colnames(integrative_10_harmonics) <- c("Observations", rep(HCP_composition$Region))
integrative_10_harmonics_df <- merge(demo, integrative_10_harmonics, by = "Observations")

young_k <- integrative_10_harmonics_df %>% 
  dplyr::filter(Age_Cog < 54) %>%
  # dplyr::filter(Age_Cog >= 45 & Age_Cog <= 65) %>%
  # dplyr::filter(Age_Cog > 65) %>%
  .[, c(17:376)] %>% 
  colMeans() %>%
  as.data.frame() %>% 
  rownames_to_column() %>% 
  mutate(new_label = gsub("\\.", "-", rowname))

old_k <- integrative_10_harmonics_df %>% 
  # dplyr::filter(Age_Cog < 45) %>%
  # dplyr::filter(Age_Cog >= 45 & Age_Cog <= 65) %>%
  dplyr::filter(Age_Cog >= 54) %>%
  .[, c(17:376)] %>% 
  colMeans() %>%
  as.data.frame() %>% 
  rownames_to_column() %>% 
  mutate(new_label = gsub("\\.", "-", rowname))


new_plot_k <- cbind(old_label = young_k$rowname, new_label = young_k$new_label,
                    value = old_k$. / young_k$.) %>% as.tibble()


# Prepare the atlas
atlas <- ggsegGlasser::glasser %>%
  as.data.frame() %>%
  mutate(new_label = substring(label, 4)) %>%
  left_join(., new_plot_k, by = "new_label") %>%
  mutate(value = as.numeric(value)) %>% 
  as_brain_atlas() %>%
  as_tibble()

ggplot() +
  geom_brain(
    atlas = atlas,
    mapping = aes(fill = value),
    position = position_brain(hemi ~ side),
    color = "black",
    size = 0.05,
    show.legend = T
  ) +
  theme_void() +
  labs(title = paste0("Structure-informed functional activity averaged across time\n (Older vs. Younger)"),
                      fill = "Older // Younger") +
  scale_fill_distiller(palette = "RdBu")



# SDI -----
# Load the structure-function decoupling index
sdi <- rio::import("./nigsp_summary/sdi_masked.csv")[-1,-1] %>% 
  mutate(V2 = substring(V2, 5))
colnames(sdi) <- c("Observations", HCP_composition$Region)

# Merge with demo and cog_data
final_sdi_df <- merge(demo, sdi, by = "Observations")
# write.csv(final_sdi_df, "../Neurocognitive_analysis/dataset_for_pls_sdi.csv")


# Whole-brain SDI effect ----
whole_brain_final_sdi_df <- final_sdi_df %>% 
  rowwise() %>% 
  dplyr::mutate(whole_brain = mean(c_across(L_V1:R_p24), na.rm = TRUE)) %>% 
  ungroup() %>% 
  as.data.frame()

mod <- mgcv::gam(as.numeric(whole_brain)~s(Age_Cog, k = 3) +
                   scale(hand) + gender_code + scale(tiv_cubicmm) + scale(FD),
                 method = "REML", data = whole_brain_final_sdi_df)
summary(mod)
gratia::draw(mod)

sdi_group_level <- sdi %>% 
  .[,-1] %>% 
  colMeans() %>%
  as.data.frame() %>% 
  rownames_to_column() %>%
  mutate(new_label = gsub("\\.", "-", rowname))
colnames(sdi_group_level) <- c("old_label", "SDI", "new_label")

atlas <- ggsegGlasser::glasser %>%
  as.data.frame() %>%
  mutate(new_label = substring(label, 4)) %>%
  left_join(., sdi_group_level, by = "new_label") %>%
  as_brain_atlas() %>%
  as_tibble()

ggplot() +
  geom_brain(
    atlas = atlas,
    mapping = aes(fill = SDI),
    position = position_brain(hemi ~ side),
    color = "black",
    size = 0.25,
    show.legend = T
  ) +
  theme_void() +
  scale_fill_distiller(palette = "RdBu")


# Fit GAM to each region SDI across the lifespan
results <- data.frame(
  element = character(),
  F_value = numeric(),
  edf = numeric(),
  P_value = numeric(),
  partial_R2 = numeric(),
  stringsAsFactors = FALSE
)

lapply(X = seq(dim(final_sdi_df)[2] - 16), FUN = fit_gam, ignore_no_first_col = 16, dataset = final_sdi_df)
results["P_value (FDR)"] <- p.adjust(results[, 4], method = "fdr")
results <- results %>% dplyr::filter(results$`P_value (FDR)` < .05,
                                     results$partial_R2>.01)

# Plot only the elements which are significant after FDR correction
new_df <- cbind(
  final_sdi_df[, 1:16],
  final_sdi_df %>% dplyr::select(any_of(results$element))
)

sign <- list() # for the sign of the trajectory
ushape <- list()
fitted_df <- list()
derv_save <- list()
age_of_onset <- list() # for the onset of the 1st_deriv
age_of_inflection <- list() # for the max of the 2nd_derv
lapply(
  X = seq(dim(results)[1]),
  FUN = main_plotting_function,
  ignore_no_first_col = 16,
  dataset = new_df,
  save_dir = "GAM/sdi/plots/all",
  save_label = "sdi"
)

sign_unlisted <- do.call(rbind, sign) %>% as.data.frame()
ushape_unlisted <- do.call(rbind, ushape) %>% as.data.frame()
age_of_onset_unlisted <- do.call(rbind, age_of_onset) %>% as.data.frame()
age_of_inflection_unlisted <- do.call(rbind, age_of_inflection) %>% as.data.frame()
sign_results <- results %>% cbind(., V1 = sign_unlisted$V1, V2 = ushape_unlisted$V1, Age_onset = age_of_onset_unlisted$Age_Cog, Age_inflection = age_of_inflection_unlisted$Age_Cog) %>%
  mutate(signed_partial_R2 = partial_R2*V1) %>% arrange(desc(partial_R2))

# write.csv(sign_results, "./GAM/sdi/sdi_age_effect.csv")
sign_results <- rio::import("./GAM/sdi/sdi_age_effect.csv")[,-1]

atlas <- ggsegGlasser::glasser %>%
  as.data.frame() %>%
  mutate(new_label = substring(label, 4)) %>%
  left_join(.,
            sign_results %>%
              mutate(new_label = gsub("\\.", "-", element)),
            by = "new_label"
  ) %>%
  as_brain_atlas() %>%
  as_tibble()

ggplot() +
  geom_brain(
    atlas = atlas,
    mapping = aes(fill = signed_partial_R2),
    position = position_brain(hemi ~ side),
    color = "black",
    size = 0.25,
    show.legend = T
  ) +
  theme_void() +
  labs(fill = "Signed partial R²") +
  scale_fill_distiller(palette = "RdBu", breaks = seq(-0.05, 0.08, 0.03), limits = c(-0.05, 0.08))

ggsave("./GAM/sdi/plots/all/sdi_age_effect.png")

# Tables for the nonlinear and linear trajectories ----

HCP_coords <- rio::import("../../ATLAS/HCPex_CAB_NP/HCP-MMP1_MNI_coord.csv")[, c(2, 4:5, 7, 10:13)] %>% as.data.frame()
HCP_coords$region[HCP_coords$region == "H"] <- "Hipp"

sign_results <- rio::import("./GAM/sdi/sdi_age_effect.csv")[,-1]
results_prep <- sign_results %>% mutate(
  new_label = gsub("\\.", "-", element),
  LR = substring(element, 1, 1),
  region = substring(new_label, 3)
)

HCP_composition <- rio::import("../data/atlas/Glasser360_RSN_composition.csv")[,2:3] %>% as.data.frame()
colnames(HCP_composition) <- c("element", "network")
results_merge <- left_join(results_prep, HCP_coords, by = c("region", "LR")) %>% 
  left_join(., HCP_composition, by = "element")

# write.csv(results_merge %>% dplyr::filter(V2 != "u"), "./GAM/sdi/sdi_age_effect_for_ridgeline.csv")

library(knitr)
library(kableExtra)

# Create and display the kable table
table_html <- results_merge %>% head(10) %>% arrange(desc(signed_partial_R2)) %>% 
  dplyr::select(element, Age_onset, Age_inflection, F_value, edf, signed_partial_R2, `P_value (FDR)`, cortex, network) %>%
  kable(
    format = "html",
    digits = 2,
    col.names = c("Region", "Age of onset\n (1st derivative)", "Age of inflection\n in the trajectory (2nd derivative)", "F (age)", "edf", "signed partial R2", "pFDR (q < 0.05)", "Location", "Network")
  ) %>%
  kable_styling(
    bootstrap_options = c("striped", "hover", "condensed", "responsive")
  ) %>%
  add_header_above(c(" " = 1, "Age-related changes in SDI" = 8)) %>%
  row_spec(0, bold = TRUE) %>%
  print()


# Analyze the type of trajectories ----
sign_results <- rio::import("./GAM/sdi/sdi_age_effect.csv")[,-1]
sign_results[is.na(sign_results)] <- 0
sign_results$cluster <- ifelse(sign_results$V2 == "u", "u", 
                               ifelse(sign_results$Age_inflection > 0 | sign_results$Age_onset >= 45, 1, -1)
) # U-shaped, 1 = Non-linear, -1 = Linear

test <-  sign_results %>% 
  dplyr::filter(partial_R2 >= 0.01) %>% 
  dplyr::filter(cluster == -1)
visu <- function(idx, label){
  atlas <- ggsegGlasser::glasser %>%
    as.data.frame() %>%
    mutate(new_label = substring(label, 4)) %>%
    left_join(., sign_results %>% 
                dplyr::filter(partial_R2 >= 0.01) %>% 
                dplyr::filter(cluster == idx) %>%
                mutate(new_label = gsub("\\.", "-", element)),
              by = "new_label"
    ) %>%
    as_brain_atlas() %>%
    as_tibble()

  
  if (idx == "u"){
    atlas$signed_partial_R2[is.na(atlas$signed_partial_R2)] <- 10
    ggplot() +
    geom_brain(
      atlas = atlas,
      mapping = aes(fill = signed_partial_R2),
      position = position_brain(hemi ~ side),
      color = "black",
      size = 0.25,
      show.legend = T
    ) +
    theme_void() +
    labs(
      title = label,
      fill = "Signed partial R2"
    ) +
    scale_fill_distiller(palette = "Purples")
  } else {
    ggplot() +
      geom_brain(
        atlas = atlas,
        mapping = aes(fill = signed_partial_R2),
        position = position_brain(hemi ~ side),
        color = "black",
        size = 0.25,
        show.legend = T
      ) +
      theme_void() +
      labs(
        title = label,
        fill = "Signed partial R2"
      ) +
      scale_fill_distiller(palette = "RdBu")
  }
}

visu(1, "Nonlinear trajectories with an inflection point in midlife")
ggsave("./GAM/sdi/plots/non_linear_shape_sdi_age_effect.png")
visu(-1, "Linear trajectories with an onset in early adulthood")
ggsave("./GAM/sdi/plots/linear_shape_sdi_age_effect.png")
visu("u", "U-shape trajectories with an inflection point in midlife")
ggsave("./GAM/sdi/plots/u_shape_sdi_age_effect.png")

# For inspecting the whiter matter tracts traversing the 'u' regions
# See the /output/TCK folder
tmp <- data.frame(element = HCP_composition$Region)
nii <- left_join(tmp, sign_results %>% dplyr::filter(V2 == "u"),
                        by = "element")
nii[is.na(nii)] <- 0
nii$signed_partial_R2[nii$signed_partial_R2 != 0] <- 1
write.csv(nii, "./GAM/sdi/sdi_for_nii.csv")

# Examine U-shape Trajectories ----
u_shape <- cbind(
  final_sdi_df[, 1:16],
  final_sdi_df %>% dplyr::select(any_of((sign_results %>% dplyr::filter(V2 == "u"))$element))
)

# Fit GAM to each region SDI across the lifespan
results <- data.frame(
  element = character(),
  F_value = numeric(),
  edf = numeric(),
  P_value = numeric(),
  partial_R2 = numeric(),
  stringsAsFactors = FALSE
)

lapply(X = seq(dim(u_shape)[2] - 16), FUN = fit_gam, ignore_no_first_col = 16, dataset = u_shape)
results["P_value (FDR)"] <- p.adjust(results[, 4], method = "fdr")
results <- results %>% dplyr::filter(results$`P_value (FDR)` < .05,
                                     results$partial_R2>.01)

sign <- list() # for the sign of the trajectory
ushape <- list()
fitted_df <- list()
derv_save <- list()
age_of_onset <- list() # for the onset of the 1st_deriv
age_of_inflection <- list() # for the max of the 2nd_derv
lapply(
  X = seq(dim(results)[1]),
  FUN = main_plotting_function,
  ignore_no_first_col = 16,
  dataset = u_shape,
  save_dir = "GAM/sdi/plots/u_shape",
  save_label = "sdi"
)

sign_unlisted <- do.call(rbind, sign) %>% as.data.frame()
ushape_unlisted <- do.call(rbind, ushape) %>% as.data.frame()
age_of_onset_unlisted <- do.call(rbind, age_of_onset) %>% as.data.frame()
age_of_inflection_unlisted <- do.call(rbind, age_of_inflection) %>% as.data.frame()
sign_results <- results %>% cbind(., V1 = sign_unlisted$V1, V2 = ushape_unlisted$V1, Age_onset = age_of_onset_unlisted$Age_Cog, Age_inflection = age_of_inflection_unlisted$Age_Cog) %>%
  mutate(signed_partial_R2 = partial_R2*V1)

# Plot
region_order <- c("L_24dd",
                  "R_24dd",
                  "R_1",
                  "L_55b"
)

df_plot <- cbind(
  Age_Cog = u_shape$Age_Cog, 
  L_24dd = fitted_df[[1]],
  R_24dd = fitted_df[[2]], 
  R_1 = fitted_df[[3]],
  L_55b = fitted_df[[4]]
) %>% 
  as.data.frame() %>% 
  pivot_longer(colnames(.)[2:ncol(.)], names_to = "Region", values_to = "value") %>%
  mutate(Region = fct_relevel(Region, region_order))  # Reorder by predefined levels

pal <- c("#AA60C8", "#D69ADE", "#EABDE6", "#FFDFEF")

df_plot %>% ggplot(aes(Age_Cog, value, color = Region)) +
  geom_hline(yintercept = 0, color = "black", linewidth = 1) +
  geom_jitter(height = 0.05, alpha = 0.025, size = 3) +
  geom_smooth(linewidth = 2, method = "gam", formula = y ~ s(x, k = 3), alpha = .5) +
  scale_x_continuous(breaks = c(18, seq(30, 80, 10), 88)) +
  scale_y_continuous(breaks = seq(-0.5, 0.1, 0.1)) +
  coord_cartesian(ylim = c(-0.5, 0.1),
                  xlim = c(18, 88)) +
  scale_color_manual(
    values = c(pal[2], 
               pal[1], 
               pal[3], 
               pal[4])
  ) +
  theme_pubclean(base_size = 30) +
  theme(legend.position = "right") +
  labs(
    x = "Age (years)",
    y = "Effect size"
  )


ggsave("./GAM/sdi/plots/u_shape_sdi_trajectory.png")

# Examine the non-linear trajectories ----
sign_results <- rio::import("./GAM/sdi/sdi_age_effect.csv")[,-1]
sign_results[is.na(sign_results)] <- 0
sign_results$cluster <- ifelse(sign_results$V2 == "u", "u", 
                               ifelse(sign_results$Age_inflection > 0 | sign_results$Age_onset >= 45, 1, -1)
) # U-shaped, 1 = Non-linear, -1 = Linear

non_linear_shape <- cbind(
  final_sdi_df[, 1:16],
  final_sdi_df %>% dplyr::select(any_of((sign_results %>% dplyr::filter(cluster == 1))$element))
)

# Fit GAM to each region SDI across the lifespan
results <- data.frame(
  element = character(),
  F_value = numeric(),
  edf = numeric(),
  P_value = numeric(),
  partial_R2 = numeric(),
  stringsAsFactors = FALSE
)

lapply(X = seq(dim(non_linear_shape)[2] - 16), FUN = fit_gam, ignore_no_first_col = 16, dataset = non_linear_shape)
results["P_value (FDR)"] <- p.adjust(results[, 4], method = "fdr")
results <- results %>% dplyr::filter(results$`P_value (FDR)` < .05,
                                     results$partial_R2>.01)

sign <- list() # for the sign of the trajectory
ushape <- list()
fitted_df <- list()
derv_save <- list()
age_of_onset <- list() # for the onset of the 1st_deriv
age_of_inflection <- list() # for the max of the 2nd_derv
lapply(
  X = seq(dim(results)[1]),
  FUN = main_plotting_function,
  ignore_no_first_col = 16,
  dataset = non_linear_shape,
  save_dir = "GAM/sdi/plots/non_linear_shape",
  save_label = "sdi"
)

sign_unlisted <- do.call(rbind, sign) %>% as.data.frame()
ushape_unlisted <- do.call(rbind, ushape) %>% as.data.frame()
age_of_onset_unlisted <- do.call(rbind, age_of_onset) %>% as.data.frame()
age_of_inflection_unlisted <- do.call(rbind, age_of_inflection) %>% as.data.frame()
sign_results <- results %>% cbind(., V1 = sign_unlisted$V1, V2 = ushape_unlisted$V1, Age_onset = age_of_onset_unlisted$Age_Cog, Age_inflection = age_of_inflection_unlisted$Age_Cog) %>%
  mutate(signed_partial_R2 = partial_R2*V1)

# Plot
region_order <- c("R_52",
                  "L_4",
                  "R_MBelt",
                  "R_lg",
                  "L_3b"
)

df_plot <- cbind(
  Age_Cog = non_linear_shape$Age_Cog, 
  R_52 = fitted_df[[1]],
  L_4 = fitted_df[[2]], 
  R_MBelt = fitted_df[[3]],
  R_lg = fitted_df[[4]],
  L_3b = fitted_df[[5]]
) %>% 
  as.data.frame() %>% 
  pivot_longer(colnames(.)[2:ncol(.)], names_to = "Hub", values_to = "value") %>%
  mutate(Hub = fct_relevel(Hub, region_order))  # Reorder by predefined levels

df_plot %>% ggplot(aes(Age_Cog, value, color = Hub)) +
  geom_hline(yintercept = 0, color = "black", linewidth = 1) +
  geom_jitter(height = 0.05, alpha = 0.025, size = 3) +
  geom_smooth(linewidth = 2, method = "gam", formula = y ~ s(x, k = 3), alpha = .5) +
  scale_x_continuous(breaks = c(18, seq(30, 80, 10), 88)) +
  scale_y_continuous(breaks = seq(-0.5, 0.2, 0.1)) +
  coord_cartesian(ylim = c(-0.5, 0.2),
                  xlim = c(18, 88)) +
  scale_color_brewer(palette = "Reds", direction = -1) +
  theme_pubclean(base_size = 25) +
  theme(legend.position = "right") +
  labs(
    x = "Age (years)",
    y = ""
  )


ggsave("./GAM/sdi/plots/non_linear_shape_sdi_trajectory_positive.png")

# Plot
region_order <- c("R_9.46d",
                  "R_6r",
                  "R_9d",
                  "R_PCV",
                  "L_POS2"
)

df_plot <- cbind(
  Age_Cog = non_linear_shape$Age_Cog, 
  R_9.46d = fitted_df[[7]],
  R_6r = fitted_df[[8]],
  R_9d = fitted_df[[9]],
  R_PCV = fitted_df[[10]],
  L_POS2 = fitted_df[[11]]
) %>%
  as.data.frame() %>% 
  pivot_longer(colnames(.)[2:ncol(.)], names_to = "Hub", values_to = "value") %>%
  mutate(Hub = fct_relevel(Hub, region_order))  # Reorder by predefined levels

df_plot %>% ggplot(aes(Age_Cog, value, color = Hub)) +
  geom_hline(yintercept = 0, color = "black", linewidth = 1) +
  geom_jitter(height = 0.05, alpha = 0.025, size = 3) +
  geom_smooth(linewidth = 2, method = "gam", formula = y ~ s(x, k = 3), alpha = .5) +
  scale_x_continuous(breaks = c(18, seq(30, 80, 10), 88)) +
  scale_y_continuous(breaks = seq(-0.5, 0.2, 0.1)) +
  coord_cartesian(ylim = c(-0.5, 0.2),
                  xlim = c(18, 88)) +
  scale_color_brewer(palette = "Blues", direction = -1) +
  theme_pubclean(base_size = 25) +
  theme(legend.position = "right") +
  labs(
    x = "Age (years)",
    y = ""
  )


ggsave("./GAM/sdi/plots/non_linear_shape_sdi_trajectory_negative.png")

# Examine the linear trajectories ----
sign_results <- rio::import("./GAM/sdi/sdi_age_effect.csv")[,-1]
sign_results[is.na(sign_results)] <- 0
sign_results$cluster <- ifelse(sign_results$V2 == "u", "u", 
                               ifelse(sign_results$Age_inflection > 0 | sign_results$Age_onset >= 45, 1, -1)
) # U-shaped, 1 = Non-linear, -1 = Linear

linear_shape <- cbind(
  final_sdi_df[, 1:16],
  final_sdi_df %>% dplyr::select(any_of((sign_results %>% dplyr::filter(cluster == -1))$element))
)

# Fit GAM to each region SDI across the lifespan
results <- data.frame(
  element = character(),
  F_value = numeric(),
  edf = numeric(),
  P_value = numeric(),
  partial_R2 = numeric(),
  stringsAsFactors = FALSE
)

lapply(X = seq(dim(linear_shape)[2] - 16), FUN = fit_gam, ignore_no_first_col = 16, dataset = linear_shape)
results["P_value (FDR)"] <- p.adjust(results[, 4], method = "fdr")
results <- results %>% dplyr::filter(results$`P_value (FDR)` < .05,
                                     results$partial_R2>.01)

sign <- list() # for the sign of the trajectory
ushape <- list()
fitted_df <- list()
derv_save <- list()
age_of_onset <- list() # for the onset of the 1st_deriv
age_of_inflection <- list() # for the max of the 2nd_derv
lapply(
  X = seq(dim(results)[1]),
  FUN = main_plotting_function,
  ignore_no_first_col = 16,
  dataset = linear_shape,
  save_dir = "GAM/sdi/plots/linear_shape",
  save_label = "sdi"
)

sign_unlisted <- do.call(rbind, sign) %>% as.data.frame()
ushape_unlisted <- do.call(rbind, ushape) %>% as.data.frame()
age_of_onset_unlisted <- do.call(rbind, age_of_onset) %>% as.data.frame()
age_of_inflection_unlisted <- do.call(rbind, age_of_inflection) %>% as.data.frame()
sign_results <- results %>% cbind(., V1 = sign_unlisted$V1, V2 = ushape_unlisted$V1, Age_onset = age_of_onset_unlisted$Age_Cog, Age_inflection = age_of_inflection_unlisted$Age_Cog) %>%
  mutate(signed_partial_R2 = partial_R2*V1)

# Plot
region_order <- c("L_V3CD",
                  "L_AAIC",
                  "L_V4",
                  "R_p24",
                  "L_Pir"
)

df_plot <- cbind(
  Age_Cog = non_linear_shape$Age_Cog, 
  L_V3CD = fitted_df[[1]],
  L_AAIC = fitted_df[[2]], 
  L_V4 = fitted_df[[3]],
  R_p24 = fitted_df[[4]],
  L_Pir = fitted_df[[5]]
) %>% 
  as.data.frame() %>% 
  pivot_longer(colnames(.)[2:ncol(.)], names_to = "Hub", values_to = "value") %>%
  mutate(Hub = fct_relevel(Hub, region_order))  # Reorder by predefined levels

df_plot %>% ggplot(aes(Age_Cog, value, color = Hub)) +
  geom_hline(yintercept = 0, color = "black", linewidth = 1) +
  geom_jitter(height = 0.05, alpha = 0.025, size = 3) +
  geom_smooth(linewidth = 2, method = "gam", formula = y ~ s(x, k = 3), alpha = .5) +
  scale_x_continuous(breaks = c(18, seq(30, 80, 10), 88)) +
  scale_y_continuous(breaks = seq(-0.8, 0.6, 0.1)) +
  coord_cartesian(ylim = c(-0.8, 0.6),
                  xlim = c(18, 88)) +
  scale_color_brewer(palette = "Reds", direction = -1) +
  theme_pubclean(base_size = 25) +
  theme(legend.position = "right") +
  labs(
    x = "Age (years)",
    y = ""
  )

ggsave("./GAM/sdi/plots/linear_shape_sdi_trajectory_positive.png")

# Plot
region_order <- c("R_23d",
                  "R_6a",
                  "L_7AL",
                  "L_PGp",
                  "R_31a"
)

df_plot <- cbind(
  Age_Cog = non_linear_shape$Age_Cog, 
  R_23d = fitted_df[[8]],
  R_6a = fitted_df[[11]], 
  L_7AL = fitted_df[[14]],
  L_PGp = fitted_df[[15]],
  R_31a = fitted_df[[16]]
) %>% 
  as.data.frame() %>% 
  pivot_longer(colnames(.)[2:ncol(.)], names_to = "Hub", values_to = "value") %>%
  mutate(Hub = fct_relevel(Hub, region_order))  # Reorder by predefined levels

df_plot %>% ggplot(aes(Age_Cog, value, color = Hub)) +
  geom_hline(yintercept = 0, color = "black", linewidth = 1) +
  geom_jitter(height = 0.05, alpha = 0.025, size = 3) +
  geom_smooth(linewidth = 2, method = "gam", formula = y ~ s(x, k = 3), alpha = .5) +
  scale_x_continuous(breaks = c(18, seq(30, 80, 10), 88)) +
  scale_y_continuous(breaks = seq(-0.8, 0.6, 0.1)) +
  coord_cartesian(ylim = c(-0.8, 0.6),
                  xlim = c(18, 88)) +
  scale_color_brewer(palette = "Blues", direction = -1) +
  theme_pubclean(base_size = 25) +
  theme(legend.position = "right") +
  labs(
    x = "Age (years)",
    y = ""
  )


ggsave("./GAM/sdi/plots/linear_shape_sdi_trajectory_negative.png")
