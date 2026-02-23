################################################################################
# Written by Clément Guichet, PhD Student
# LPNC - CNRS UMR 5105
# 2024

################################################################################

library(tidyverse)
library(readxl)
library(data.table)
library(ggpubr)
library(viridis)
library(flexplot)

rm(list = ls())
setwd("E:/Research_Projects/CamCAN_Fusion/Neurocognitive_analysis/PLS_output")

# DATA WRANGLING ----------------------------------------------------------
age <- rio::import("../dataset_for_pls_sdi.csv")$Age_Cog
Lx <- rio::import("./Lx.txt")*(-1)
Ly <- rio::import("./Ly.txt")*(-1)

BSR_BRAIN <- rio::import("./BSR_BRAIN.txt")*(-1)
BSR_BRAIN[abs(BSR_BRAIN) < 3] <- NA
BSR_COG <- rio::import("./BSR_COG.txt")*(-1)
BSR_COG[abs(BSR_COG) < 3] <- 0

# LV -----
model <- cbind(Lx, Ly, age) %>% as.data.frame() %>% janitor::clean_names()

lv = 1
latent_scores <- cbind(x = model[,lv], y = model[,lv + 10], age = age) %>% as.data.frame()
mod <- mgcv::gam(x~s(age, k = 3), method = "REML", data = latent_scores)
summary(mod)
gratia::draw(mod)

mod <- mgcv::gam(y~s(age, k = 3), method = "REML", data = latent_scores)
summary(mod)
gratia::draw(mod)


for (lv in seq(2)){
  # ggplot_model <- ggplot(model, aes(x = model[,lv], y = model[,lv + 10], color = age)) +
  #   # geom_smooth(method = "gam", color = "black", size = 2, alpha = 0.3, formula = y ~ s(x, k=3)) +
  #   geom_point(aes(color = age), size = 5) +
  #   # scale_y_continuous(limits = c(-2, 4), breaks = seq(-2, 4, 2)) +
  #   scale_color_viridis(name = 'Cognitive age', discrete = F, option = "magma")+
  #   labs(
  #     color = "Age groups",
  #     title = paste0("LC",lv)
  #   ) +
  #   theme_pubr(base_size = 14)
  # print(ggplot_model)
  
  latent_scores <- cbind(x = model[,lv], y = model[,lv + 10], age = age) %>% as.data.frame() %>% 
    pivot_longer(c("x", "y"), names_to = "PLS model", values_to = "Values")
  
  lv_plot <- latent_scores %>%
    group_by(`PLS model`) %>% 
    mutate(Values = scale(Values)) %>% 
    ggplot(aes(age, Values, color = `PLS model`)) +
    geom_hline(yintercept = 0, color = "grey", linetype = "dashed") +
    geom_jitter(alpha=0.25, size = 2.5) +
    geom_smooth(linewidth = 3, method = "gam", formula = y ~ s(x,k=3), alpha = 0.2) +
    scale_x_continuous(breaks = seq(20, 90, 10)) +
    # scale_y_continuous(breaks = seq(-1.5, 1, 0.5)) +
    coord_cartesian(ylim = c(-3, 3)) +
    scale_color_manual(values = c("#2166ac", "#a6611a"), 
                       labels = c("Brain", "Cognition")) +
    theme_pubclean(base_size = 16) +
    labs(
      y = paste0("Latent score ",lv),
      x = "Age (years)"
    )
  print(lv_plot)
  ggsave(paste0("./LC",lv, ".png"))
}

# BSR COG -----

design_names <- c(
  "Stabilizes",
  "Accelerates",
  "Cattell Task",
  "Proverb Task",
  "Naming Task",
  "ToT",
  "Hotel Task",
  "Sentence Comp",
  "Story Recall Task",
  "Verbal Fluency Task"
)

library(ggchicklet)
for (lv in seq(2)) {
  plot_BSR <- cbind(score = round(BSR_COG[1:nrow(BSR_COG), lv], 2), design_names) %>%
    as.data.frame() %>%
    mutate_at(vars(score), funs(as.numeric(.))) %>%
    dplyr::filter(abs(score) >= 3)
  
  plot_BSR$design_names <- fct_reorder(plot_BSR$design_names, plot_BSR$score, .desc = FALSE)
  
  # Fix color scale conditions
  # if (min(plot_BSR$score) < 0 & max(plot_BSR$score) > 0) {
  #   pal <- scale_fill_distiller(palette = "BrBG", direction = -1)
  # } else if (max(plot_BSR$score) < 0) {  # All negative
  #   pal <- scale_fill_distiller(palette = "Greens", direction = 1)
  # } else if (min(plot_BSR$score) > 0) {  # All positive
  #   pal <- scale_fill_distiller(palette = "Browns", direction = 1)
  # }
  
  pal <- scale_fill_distiller(palette = "YlOrBr", direction = 1)
  
  gg_BSR <- ggplot(plot_BSR, aes(x = design_names, y = score)) +
    geom_chicklet(radius = grid::unit(5, "mm"), aes(fill = score, alpha = .8)) +
    pal +
    # scale_y_continuous(limits = c(-23, 23), breaks = seq(-20, 20, 5)) +
    coord_flip() +
    geom_text(aes(y = 1, label = design_names, family = 'Arial', fontface = "bold", hjust =  "left"), size = 5) +
    geom_text(aes(y = -0.2, label = score, family = 'Arial', fontface = "bold", hjust = "right"), size = 5) +
    theme_pubr(base_size = 16, legend = "none") +
    labs(subtitle = paste0("Salient Cognitive changes - LC", lv)) +
    theme(
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank(),
      axis.title.x = element_blank()
    )
  
  print(gg_BSR)
  # ggsave(paste0("./BSR_COG_LC",lv, ".png"))
}

# BSR BRAIN -----
# Load the atlas
HCP_composition <- rio::import("../../data/atlas/Glasser360_RSN_composition.csv")
plot_BSR_BRAIN <- BSR_BRAIN %>% mutate(element = HCP_composition$Region,
                                       network = HCP_composition$network)
write.csv(plot_BSR_BRAIN, "./sdi_pls_RSN.csv")

library(ggseg)
library(ggsegGlasser)

for (lv in seq(3)) {
  
  tmp <- cbind(lv = plot_BSR_BRAIN[,lv],
               element = plot_BSR_BRAIN[,11]
  ) %>% as.data.frame()
  
  max <- round(max(abs(plot_BSR_BRAIN[,lv])),1)
  print(max)
  
  atlas <- ggsegGlasser::glasser %>%
    as.data.frame() %>%
    mutate(new_label = substring(label, 4)) %>%
    left_join(.,
              tmp %>% mutate(new_label = gsub("\\.", "-", element)),
              by = "new_label"
    ) %>% 
    as_brain_atlas() %>%
    as_tibble()
  
  gg <- ggplot() +
    geom_brain(
      atlas = atlas,
      mapping = aes(fill = as.numeric(lv)),
      position = position_brain(hemi ~ side),
      color = "black",
      size = 0.25,
      show.legend = T
    ) +
    theme_void() +
    labs(
      title = paste0("Salient SDI changes - LC",lv),
      fill = "BSR value"
    ) +
    scale_fill_distiller(palette = "RdBu", breaks = c(-max, -3, 3, max), limits = c(-max*1.1, max*1.1))
  print(gg)
  ggsave(paste0("./BSR_BRAIN_LC",lv, ".png"))
}



# Tables
HCP_coords <- rio::import("../../../ATLAS/HCPex_CAB_NP/HCP-MMP1_MNI_coord.csv")[, c(2, 4:5, 7, 10:13)] %>% as.data.frame()
HCP_coords$region[HCP_coords$region == "H"] <- "Hipp"

results_prep <- plot_BSR_BRAIN %>% mutate(
  new_label = gsub("\\.", "-", element),
  LR = substring(element, 1, 1),
  region = substring(new_label, 3)
)

results_merge <- left_join(results_prep, HCP_coords, by = c("region", "LR"))
results_merge[is.na(results_merge)] <- 0

library(knitr)
library(kableExtra)

# Create and display the kable table
for (lv in seq(3)) {
  header_title <- setNames(5, paste0("Salient SDI changes - LC", lv)) 
  
  r1 <- results_merge[, c(lv, 11:ncol(results_merge))] %>% 
    arrange(desc(.[,1])) %>% 
    head(10)
  
  r2 <- results_merge[, c(lv, 11:ncol(results_merge))] %>% 
    arrange(.[,1]) %>% 
    head(10)
  
  rbind(r1, r2) %>% dplyr::filter(colnames(.)[1] != 0) %>% 
    dplyr::select(colnames(.)[1], element, regionLongName, cortex, network) %>% 
    kable(
      format = "html",
      digits = 2,
      col.names = c("BSR", "Region", "Substrate", "Location", "Network")
    ) %>%
    kable_styling(
      bootstrap_options = c("striped", "hover", "condensed", "responsive"),
      full_width = FALSE,
      position = "center"
    ) %>%
    add_header_above(header_title) %>%  # Use the properly defined named vector
    row_spec(0, bold = TRUE) %>%  
    row_spec(1:10, font_size = 14) %>%  
    column_spec(1, bold = TRUE) %>%  
    print()
}


# ALL -----
library(png)      # Load PNG images
library(grid)     # Convert images to grobs (grid objects)
library(gridExtra)    # Use multiplot for arranging images

for (lv in seq(3)){
  # Load images
  img1 <- readPNG(paste0("./BSR_BRAIN_LC", lv, ".png"))
  img2 <- readPNG(paste0("./BSR_COG_LC", lv, ".png"))
  img3 <- readPNG(paste0("./LC", lv, ".png"))
  
  # Convert images to grid objects
  g1 <- rasterGrob(img1, interpolate = TRUE)
  g2 <- rasterGrob(img2, interpolate = TRUE)
  g3 <- rasterGrob(img3, interpolate = TRUE)
  
  # Use multiplot to display the images in a 2x2 grid
  svg(paste0("./PLS_results_LC",lv, ".svg"))  # Set resolution
  grid.arrange(g3, g2, g1, nrow = 1)
  dev.off()
}
