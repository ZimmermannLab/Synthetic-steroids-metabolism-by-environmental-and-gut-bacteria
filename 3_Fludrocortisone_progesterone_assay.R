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

#### Testosterone acetate ----
df_raw <- read_csv(paste0(wd_path, "/Input/Fludrocortisone_progesterone.csv")) %>% 
  filter(condition != "sterile") %>%  
  filter(time != 1) # Pipetting error

plot_data <- df_raw %>% 
  group_by(name, time, condition, metabolite) %>% 
  summarise(mean_area = mean(area), sd_area = sd(area), .groups = "drop")

for (n in unique(plot_data$name)) {
  
  df <- plot_data %>% filter(name == n)
  
  mets <- unique(df$metabolite)
  df <- df %>%
    mutate(metabolite = factor(metabolite,
                               levels = c(intersect(n, mets),
                                          sort(setdiff(mets, n)))))
  
  p <- ggplot(df, aes(
    x = time,
    y = mean_area,
    color = condition,
    fill = condition,
    group = condition
  )) +
    geom_ribbon(
      aes(
        ymin = pmax(mean_area - sd_area, 0),
        ymax = mean_area + sd_area
      ),
      alpha = 0.2,
      color = NA
    ) +
    geom_line(linewidth = 1) +
    geom_point(size = 2.5) +
    scale_color_viridis_d(option = "D", begin = 0, end = 0.85) +
    scale_fill_viridis_d(option = "D", begin = 0, end = 0.85) +
    scale_y_continuous(labels = scientific_10) +
    facet_wrap(~ metabolite, ncol = 1, scales = "free_y") +
    coord_cartesian(ylim = c(0, NA)) +
    theme_minimal(base_size = 14) +
    labs(
      x = "Time, h",
      y = "Peak Area"
    ) +
    theme(
      plot.title = element_text(size = 22, face = "bold", hjust = 0.5),
      axis.title.x = element_text(size = 20, face = "bold", color = "black"),
      axis.title.y = element_text(size = 20, face = "bold", color = "black"),
      axis.text = element_text(size = 18, color = "black"),
      strip.text = element_text(size = 20, face = "bold"),
      legend.title = element_blank(),
      legend.text = element_text(size = 24),
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 1.5
      )
    )
  
  ggsave(
    filename = file.path(wd_path, "Plots",
                         paste0("3_",gsub("[^A-Za-z0-9_-]", "_", n), "_timecourse.pdf")),
    plot = p,
    width = 10,
    height = 9,
    units = "in",
    dpi = 300,
    device = cairo_pdf
  )
}

