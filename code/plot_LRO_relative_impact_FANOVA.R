## =========================================================
## plot_LRO_relative_impact_FANOVA.R (changed 9/11/2026)
## =========================================================

rm(list = ls())

## -------------------------------
## 1. Configuration and Loading
## -------------------------------
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales) 

summary_file <- "Results/senescence analysis/all_species_summary_stats.csv"
output_dir   <- "Results"

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)


## -------------------------------
## 2. Data Reading and Cleaning
## -------------------------------
df <- read.csv(summary_file, stringsAsFactors = FALSE)

# Ensure model factor order (Senescence first as baseline)
df$model <- factor(df$model, levels = c(
  "Senescence", 
  "No-senescence", 
  "No-actuarial/Yes-reproductive", 
  "Yes-actuarial/No-reproductive"
))

## Create a new csv to store the effect of actuarial senescence/reproductive senescence/interaction

    ##Calculate the effect of both kinds of senescence and effect of interaction on LRO

####No senescence as baseline

df_relative_No <- df %>%
  select(species, model, mean_LRO, var_LRO, skew_LRO) %>%
  pivot_wider(names_from = model, values_from = c(mean_LRO, var_LRO, skew_LRO)) %>%
  mutate(
    
    # 1. import baseline value
    base_Mean = (`mean_LRO_No-senescence`),
    base_Var  = (`var_LRO_No-senescence` ),
    base_Skew = (`skew_LRO_No-senescence`),
    
    # 2. effect of actuarial senescence
    act_Mean = (`mean_LRO_Yes-actuarial/No-reproductive` - `mean_LRO_No-senescence`),
    act_Var  = (`var_LRO_Yes-actuarial/No-reproductive`  - `var_LRO_No-senescence` ),
    act_Skew = (`skew_LRO_Yes-actuarial/No-reproductive` - `skew_LRO_No-senescence`),
    
    # 3. effect of reproductive senescence
    repro_Mean = (`mean_LRO_No-actuarial/Yes-reproductive` - `mean_LRO_No-senescence`),
    repro_Var  = (`var_LRO_No-actuarial/Yes-reproductive`  - `var_LRO_No-senescence` ),
    repro_Skew = (`skew_LRO_No-actuarial/Yes-reproductive` - `skew_LRO_No-senescence`),
    
    # 4. effect of interaction
    inter_Mean = (`mean_LRO_Senescence` 
                  - `mean_LRO_No-senescence` #baseline
                  - `act_Mean` #effect of actuarial
                  - `repro_Mean`),#effect of reproductive
    
    inter_Var  = (`var_LRO_Senescence`  
                  - `var_LRO_No-senescence`  
                  - `act_Var` 
                  - `repro_Var`),
    
    inter_Skew = (`skew_LRO_Senescence` 
                  - `skew_LRO_No-senescence` 
                  - `act_Skew`
                  - `repro_Skew`),
    
    # 5. effect of both
    total_Mean = (`mean_LRO_Senescence`  - `mean_LRO_No-senescence`),
    total_Var  = (`var_LRO_Senescence`  - `var_LRO_No-senescence`),
    total_Skew = (`skew_LRO_Senescence` - `skew_LRO_No-senescence`),
    
    ## 6.convert to percentage
    total_Mean = total_Mean / base_Mean * 100,
    act_Mean   = act_Mean   / base_Mean * 100,
    repro_Mean = repro_Mean / base_Mean * 100,
    inter_Mean = inter_Mean / base_Mean * 100,
    
    total_Var  = total_Var  / base_Var * 100,
    act_Var    = act_Var    / base_Var * 100,
    repro_Var  = repro_Var  / base_Var * 100,
    inter_Var  = inter_Var  / base_Var * 100,
    
    total_Skew = total_Skew / abs(base_Skew) * 100,
    act_Skew   = act_Skew   / abs(base_Skew) * 100,
    repro_Skew = repro_Skew / abs(base_Skew) * 100,
    inter_Skew = inter_Skew / abs(base_Skew) * 100
    
  ) %>%
  select(species, starts_with(c("base_","act_", "repro_", "inter_", "total_"))) %>%
  mutate(baseline = "No-senescence")


####Full senescence as baseline


df_relative_Full <- df %>%
  select(species, model, mean_LRO, var_LRO, skew_LRO) %>%
  pivot_wider(names_from = model, values_from = c(mean_LRO, var_LRO, skew_LRO)) %>%
  mutate(
    
    # 1. import baseline value
    base_Mean = (`mean_LRO_Senescence`),
    base_Var  = (`var_LRO_Senescence` ),
    base_Skew = (`skew_LRO_Senescence`),
    
    # 2. effect of removing actuarial senescence
    act_Mean = (`mean_LRO_No-actuarial/Yes-reproductive` - `mean_LRO_Senescence`),
    act_Var  = (`var_LRO_No-actuarial/Yes-reproductive`  - `var_LRO_Senescence` ),
    act_Skew = (`skew_LRO_No-actuarial/Yes-reproductive` - `skew_LRO_Senescence`),
    
    # 3. effect of removing reproductive senescence 
    repro_Mean = (`mean_LRO_Yes-actuarial/No-reproductive` - `mean_LRO_Senescence`),
    repro_Var  = (`var_LRO_Yes-actuarial/No-reproductive`  - `var_LRO_Senescence` ),
    repro_Skew = (`skew_LRO_Yes-actuarial/No-reproductive` - `skew_LRO_Senescence`),
    
    # 4. effect of interaction
    inter_Mean = (`mean_LRO_No-senescence`
                  - `mean_LRO_Senescence` #baseline
                  - `act_Mean` #effect of actuarial
                  - `repro_Mean`),#effect of reproductive
    
    inter_Var  = (`var_LRO_No-senescence`  
                  - `var_LRO_Senescence` 
                  - `act_Var` 
                  - `repro_Var`),
    
    inter_Skew = (`skew_LRO_No-senescence` 
                  - `skew_LRO_Senescence`
                  - `act_Skew`
                  - `repro_Skew`),
    
    # 5. effect of both
    total_Mean = (`mean_LRO_No-senescence` - `mean_LRO_Senescence`),
    total_Var  = (`var_LRO_No-senescence`  - `var_LRO_Senescence`),
    total_Skew = (`skew_LRO_No-senescence` - `skew_LRO_Senescence`),
    
    ## 6.convert to percentage
    total_Mean = total_Mean / base_Mean * 100,
    act_Mean   = act_Mean   / base_Mean * 100,
    repro_Mean = repro_Mean / base_Mean * 100,
    inter_Mean = inter_Mean / base_Mean * 100,
    
    total_Var  = total_Var  / base_Var * 100,
    act_Var    = act_Var    / base_Var * 100,
    repro_Var  = repro_Var  / base_Var * 100,
    inter_Var  = inter_Var  / base_Var * 100,
    
    total_Skew = total_Skew / abs(base_Skew) * 100,
    act_Skew   = act_Skew   / abs(base_Skew) * 100,
    repro_Skew = repro_Skew / abs(base_Skew) * 100,
    inter_Skew = inter_Skew / abs(base_Skew) * 100
    
  ) %>%
  select(species, starts_with(c("base_","act_", "repro_", "inter_","total_"))) %>%
  mutate(baseline = "Senescence")


###Save as a csv

df_relative_LRO <- bind_rows(df_relative_No, df_relative_Full) %>%
  pivot_longer(
    cols = -c(species, baseline),
    names_to = c("Effect", "Metric"),
    names_sep = "_"
  ) %>%
  mutate(
    Effect = recode(Effect, base = "Baseline", total = "Total", act = "Actuarial", repro = "Reproductive", inter = "Interaction")
  )

write.csv(df_relative_LRO, file.path(output_dir, "LRO_decomposition.csv"), row.names = FALSE)



## -------------------------------
## 3. Plotting
## -------------------------------
 
library(ggh4x)

  ##Colour
plot_colour <- c("Total"     = "#33450c",   # dark olive
                 "Actuarial"    = "#6a9a1f",   # dark yellow-green
                 "Reproductive" = "#a7c957",   # yellow-green
                 "Interaction"  = "#e9f5c9")   # pale yellow-green

  ##Plot
df_relative_LRO <- df_relative_LRO %>%
  filter(Effect != "Baseline")  %>%
  mutate(Effect = factor(Effect,
                         levels = c( "Total", "Actuarial", "Reproductive", "Interaction"))) %>%
  mutate(Metric = factor(Metric,
                         levels = c("Mean", "Var", "Skew")))


p_summary <- ggplot(df_relative_LRO, aes(x = Effect,y = value, fill = Effect )) +
              scale_y_continuous(transform = pseudo_log_trans(sigma = 1), labels = label_number(suffix = "%"))+
              geom_hline(yintercept = 0, colour = "gray", linewidth = 0.5) +
              geom_boxplot(outlier.shape = NA, alpha = 0.45, width = 0.6) +
              geom_jitter(aes(colour = Effect), width = 0.15, size = 1.3, alpha = 0.8, shape = 21) +
              facet_grid2(baseline ~ Metric, scales = "free", independent = "y", switch = "y")+
              scale_fill_manual(values = plot_colour)  +
              scale_colour_manual(values = plot_colour) +
              labs(x=NULL, y = "% contributions to LRO (symlog)")+
              theme_bw(base_size = 36) +
              theme(
                     legend.position = "none",
                     axis.text.x  = element_text(angle = 20, hjust = 1, size = 24),  
                     axis.title.y = element_text(size = 28),                          
                     strip.text   = element_text(face = "bold"),
                     strip.placement = "outside", strip.background = element_blank()
  )

##save the plot
ggsave(file.path("Results/summary figures", "LRO_summary_box_scatter.png"),
       p_summary, width = 30, height = 20, dpi = 300)
              


## -------------------------------
## 4. Illustrative plots for selected species
## -------------------------------

plot_FANOVA_species <- function(species_name){
  
  d <- df_relative_LRO %>%
    filter(species == species_name)
  
  ggplot(d, aes(x = Effect,y = value, fill = Effect )) +
    scale_y_continuous(transform = pseudo_log_trans(sigma = 0.1))+
    geom_hline(yintercept = 0, colour = "gray", linewidth = 0.5) +
    geom_col(colour = "#2a2a2a", width = 0.7) +
    facet_grid2(baseline ~ Metric, scales = "free", independent = "y", switch = "y") +
    scale_fill_manual(values = plot_colour)  +
    labs(x=NULL, y = "contributions to LRO (symlog)")+
    theme_bw(base_size = 36) +
    theme(
      legend.position = "none",
      axis.text.x  = element_text(angle = 20, hjust = 1, size = 24),  
      axis.title.y = element_text(size = 28),                          
      strip.text   = element_text(face = "bold"),
      strip.placement = "outside", strip.background = element_blank()
    )
}


## Short-lived species
  # Species 1: Sparrow hawk

  plot_hawk <- plot_FANOVA_species("Accipiter nisus")
  
  ggsave(file.path("Results", "LRO_FANOVA_hawk.png"),
         plot_hawk, width = 30, height = 20, dpi = 300)
  

## Long-lived species
  # Species 2: Killer whale
  
  plot_whale <- plot_FANOVA_species("Orcinus orca")
  
  ggsave(file.path("Results", "LRO_FANOVA_whale.png"),
         plot_whale, width = 30, height = 20, dpi = 300)

##Trace these species in the summary plot
  
  highlight_sp <- c("Accipiter nisus", "Orcinus orca")  
  
  p_summary_hl <- ggplot(df_relative_LRO, aes(x = Effect, y = value, fill = Effect)) +
    scale_y_continuous(transform = pseudo_log_trans(sigma = 0.1)) +
    geom_hline(yintercept = 0, colour = "gray", linewidth = 0.5) +
    geom_boxplot(outlier.shape = NA, alpha = 0.45, width = 0.6) +
    geom_point(data = filter(df_relative_LRO, species %in% highlight_sp),    ####ADD highlighted species here!
               aes(shape = species), colour = "black", size = 5) +
    scale_shape_manual(values = c("Accipiter nisus" = 1, "Orcinus orca" = 2)) +
    facet_grid2(baseline ~ Metric, scales = "free", independent = "y", switch = "y") +
    scale_fill_manual(values = plot_colour) +
    labs(x = NULL, y = "contributions to LRO (symlog)") +
    theme_bw(base_size = 36) +
    theme(
      legend.position = "right",
      axis.text.x  = element_text(angle = 20, hjust = 1, size = 24),
      axis.title.y = element_text(size = 28),
      strip.text   = element_text(face = "bold"),
      strip.placement = "outside", strip.background = element_blank() 
    ) +
    guides(fill = "none", colour = "none",    
           shape = guide_legend(title = "Species"))  
  
  ggsave(file.path("Results/summary figures", "LRO_FANOVA_highlight.png"),
         p_summary_hl, width = 30, height = 20, dpi = 300)