rm(list = ls())

#### Import libraries ----
library(tidyverse)
library(viridis)
library(scales) 

scientific_10 <- function(x) {   
  parse(text = gsub("e\\+*", " %*% 10^", scientific_format()(x)))}

#### SET PATH ----
wd_path <- getwd()
setwd(wd_path)

data <- read_csv(paste0(wd_path, "/Input/Enzyme_assay.csv"))

summary_data <- data %>%
  group_by(name, metabolite, condition, time) %>%
  summarise(
    mean_area = mean(area, na.rm = TRUE),
    sd_area = sd(area, na.rm = TRUE),
    .groups = "drop")

# Per compound
control <- "no_enzyme"
enzymes <- setdiff(unique(summary_data$condition), control)

for (n in unique(summary_data$name)) {
  
  df <- summary_data %>%
    filter(name == n) %>%
    mutate(condition = factor(condition, levels = c(enzymes, control)))
  
  # Substrate panel first, products after (as in the template)
  mets <- unique(df$metabolite)
  df <- df %>%
    mutate(metabolite = factor(metabolite,
                               levels = c(intersect(n, mets),
                                          sort(setdiff(mets, n)))))
  
  p <- ggplot(df, aes(x = time, y = mean_area, color = condition,
                      fill = condition, group = condition)) +
    geom_ribbon(aes(ymin = pmax(mean_area - sd_area, 0), ymax = mean_area + sd_area),
                alpha = 0.2,
                color = NA) +
    geom_line(linewidth = 1) +
    geom_point(size = 2.5) +
    scale_color_viridis_d(option = "D", begin = 0, end = 0.85) +
    scale_fill_viridis_d(option = "D", begin = 0, end = 0.85) +
    scale_y_continuous(labels = scientific_10) +
    facet_wrap(~ metabolite, ncol = 1, scales = "free_y") +
    coord_cartesian(ylim = c(0, NA)) +
    theme_minimal(base_size = 14) +
    labs(title = n,
         x = "Time, min",
         y = "Peak Area") +
    theme(
      plot.title = element_text(size = 22, face = "bold", hjust = 0.5),
      axis.title.x = element_text(size = 20, face = "bold", color = "black"),
      axis.title.y = element_text(size = 20, face = "bold", color = "black"),
      axis.text = element_text(size = 18, color = "black"),
      strip.text = element_text(size = 20, face = "bold"),
      legend.position = "bottom",
      legend.direction = "vertical",
      legend.title = element_blank(),
      legend.text = element_text(size = 20),
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 1.5
      ))
  
  print(p)
  
  ggsave(
    filename = file.path(wd_path, "Plots",
                         paste0("4_", gsub("[^A-Za-z0-9_-]", "_", n), "_enzyme_assay.pdf")),
    plot = p,
    width = 6,
    height = 9,
    units = "in",
    dpi = 300,
    device = cairo_pdf
  )
}
