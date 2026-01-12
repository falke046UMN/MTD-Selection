library(dplyr)
library(stringr)
library(ggplot2)
library(tidyr)
library(kableExtra)
library(patchwork)

add_details <- function(dat){
  dat$scenario <- str_extract(dat$file, pattern = "(?<=d).-.")
  dat$D1 <- as.integer(str_extract(dat$file, pattern = "(?<=d).(?=-)"))
  dat$D2 <- as.integer(str_extract(dat$file, pattern = "(?<=-).(?=_)"))
  dat$scenario <- factor(dat$scenario, 
                         levels = c("4-1", "5-1", "6-1", "4-3", "5-3", "6-2"),
                         labels = c("J=4", "J=5", "J=6", "J=4, K=3", "J=5, K=3", "J=6, K=2"))
  dat$escalation <- factor(str_extract(dat$file, pattern = "(keyboard|boin|crm)"), 
                           levels = c("boin", "crm", "keyboard"),
                           labels = c("BOIN", "CRM", "Keyboard"))
  dat$n <- factor(str_extract(dat$file, pattern = "(30|24)"))
  dat$agents <- ifelse(str_detect(dat$file, pattern = "multi"), 2L, 1L)
  dat <- dat%>%
         filter(file != "overall", n == 30)
  return(dat)
}

mtd <- add_details(read.csv("output/Results/MTD_Results.csv"))%>%
         filter(method != "mtd_cir" | agents != 2)%>%
         mutate(pcs = 100*pcs,
                mse = sqrt(mse),
                method = factor(case_match(method,
                                   "mtd_lpt" ~ "Obs",
                                   "mtd_ipt" ~ "IR",
                                   "mtd_cir" ~ "CIR",
                                   "mtd_bclad" ~ "BC Obs",
                                   "mtd_bciso" ~ "BC IR",
                                   "mtd_crmppost" ~ "CRM",
                                   "mtd_crmpplug" ~ "CRM Plug-in"),
                                levels = c("Obs", "IR", "CIR", "BC Obs", "BC IR", "CRM", "CRM Plug-in")))%>%
       filter(!is.na(method))

pe <- add_details(read.csv("output/Results/PointEstimate_Results.csv"))%>%
      filter(method != "pe_cir" | agents != 2)%>%
      mutate(mse = sqrt(mse),
             method = factor(case_match(method,
                                  "pe_obs" ~ "Obs",
                                  "pe_iso" ~ "IR",
                                  "pe_cir" ~ "CIR",
                                  "pe_bcobs" ~ "BC Obs",
                                  "pe_bciso" ~ "BC IR",
                                  "pe_crmppost" ~ "CRM",
                                  "pe_crmpplug" ~ "CRM Plug-in"), 
                             levels = c("Obs", "Iso Reg", "CIR", "BC Obs", "BC IR", "CRM", "CRM Plug-in")))%>%
  filter(!is.na(method))

ci <- add_details(read.csv("output/Results/CredibleIntervals_Results.csv"))%>%
      filter(method != "ci_cir" | agents != 2)%>%
      filter(method != "ci_morris" | agents != 2)%>%
      mutate(coverage = 100*coverage,
             method = factor(case_match(method,
                                  "ci_beta" ~ "Beta Binomial",
                                  "ci_morris" ~ "Obs MCI",
                                  "ci_cir" ~ "CIR MCI",
                                  "ci_crmpquant" ~ "CRM Quantiles",
                                  "ci_crmphpd" ~ "CRM HPD"),
                                  levels = c("Beta Binomial", "Obs MCI", "CIR MCI", "CRM Quantiles", "CRM HPD")))%>%
  filter(!is.na(method))



#### MTD Selection ####
mtd_results_overall <- mtd %>%
  group_by(method, agents)%>%
  summarize(
    pcs = sprintf(mean(pcs, na.rm = TRUE), fmt = "%.1f"), 
    mse = sprintf(mean(mse, na.rm = TRUE), fmt = "%.3f"), .groups = "drop")%>%
  ungroup()

mtd_results_D1 <- mtd %>%
  group_by(method, agents, scenario, D1)%>%
  summarize(
    pcs = sprintf(mean(pcs, na.rm = TRUE), fmt = "%.1f"), 
    mse = sprintf(mean(mse, na.rm = TRUE), fmt = "%.3f"), .groups = "drop")%>%
  ungroup()%>%
  pivot_wider(id_cols = c(method, agents), names_from = D1, names_prefix = "J=", values_from = c(pcs, mse))

mtd_results_escalation <- mtd %>%
  group_by(method, agents, escalation)%>%
  summarize(
    pcs = sprintf(mean(pcs, na.rm = TRUE), fmt = "%.1f"), 
    mse = sprintf(mean(mse, na.rm = TRUE), fmt = "%.3f"), .groups = "drop")%>%
  ungroup()%>%
  pivot_wider(id_cols = c(method, agents), names_from = escalation, values_from = c(pcs, mse))

mtd_results_pcs <- mtd_results_overall%>%
  select(!contains("mse"))%>%
  merge(mtd_results_D1%>%select(!contains("mse")))%>%
  merge(mtd_results_escalation%>%select(!contains("mse")))%>%
  arrange(agents, method)%>%
  rename(Method = method, Agents = agents, ` ` = pcs)%>%
  rename_with(\(x)gsub(x, pattern = "pcs_", replacement = ""))%>%
  kbl(format = "latex", 
      booktabs = TRUE, 
      linesep = "", 
      escape = FALSE)%>%
  add_header_above(header = c(" " = 1, " " = 1, "Overall" = 1, "By Scenario" = 3, "By Escalation" = 3))%>%
  cat(file = "output/Tables/mtd_results_pcs.tex")
  

mtd_results_mse <- mtd_results_overall%>%
  select(!contains("pcs"))%>%
  merge(mtd_results_D1%>%select(!contains("pcs")))%>%
  merge(mtd_results_escalation%>%select(!contains("pcs")))%>%
  arrange(agents, method)%>%
  rename(Method = method, Agents = agents, ` ` = mse)%>%
  rename_with(\(x)gsub(x, pattern = "mse_", replacement = ""))%>%
  kbl(format = "latex", 
      booktabs = TRUE, 
      linesep = "", 
      escape = FALSE)%>%
  add_header_above(header = c(" " = 1, " " = 1, "Overall" = 1, "By Scenario" = 3, "By Escalation" = 3))%>%
  cat(file = "output/Tables/mtd_results_mse.tex")


(mtd_plot <- (ggplot(mtd, mapping = aes(x = method, y = pcs, color = scenario)) + 
  geom_point(mapping = aes(shape = escalation, group = escalation), position = position_dodge(width = 0.5))+
  labs(y = "PCS", x = "", shape = "Escalation", color = "Scenario")+
  lims(y = c(0,70))+
  scale_shape_manual(values=c(15, 16, 17))+
    geom_vline(aes(xintercept = ifelse(0 < as.numeric(method) & as.numeric(method)<7, as.numeric(method)+0.5,NA)), color = "white", linewidth = 0.25) +
  theme(axis.text = element_text(size = 8), panel.grid.major.x = element_blank())) /
(ggplot(mtd, mapping = aes(x = method, y = mse, color = scenario)) + 
    geom_point(mapping = aes(shape = escalation, group = escalation), position = position_dodge(width = 0.5))+
   lims(y = c(0.07, 0.15))+
    labs(y = "RMSE", x = "Method", shape = "Escalation", color = "Scenario")+
    scale_shape_manual(values=c(15, 16, 17))+
    geom_vline(aes(xintercept = ifelse(0 < as.numeric(method) & as.numeric(method)<7, as.numeric(method)+0.5,NA)), color = "white", linewidth = 0.25) +    
   theme(axis.text = element_text(size = 8), panel.grid.major.x = element_blank()))+ 
plot_layout(guides = 'collect'))


ggsave(mtd_plot,
       filename = "output/Figures/mtd_results_fig.png", 
       device = "png", units = "px",
       width = 1400, height = 1200, scale = 1.5)


## By Dose Level
mtd_dose <- pivot_longer(mtd%>%
                          select(-pcs,-mse), 
                        cols = contains("_"), 
                        names_to = c(".value", "dose"),
                        names_pattern = "(pcs|mse)_(.*)",
                        names_transform = list(dose = as.integer))%>%
  filter(dose <= D1*D2, mse > 0)%>%
  summarise(pcs = mean(pcs),
            mse = mean(mse), 
            .by = c(method, scenario, D1, D2, dose))%>%
  mutate(dose = factor(ifelse(D2 == 1, dose, paste0("(", ((dose-1) %% D1)+1, ",", ((dose-1) %/% D1) + 1, ")")), 
                       levels = c(1:6, paste0("(", rep(1:6, 3), ",", rep(1:3, each = 6),")"))),
         scenario = factor(scenario, levels = c("J=4", "J=4, K=3", "J=5", "J=5, K=3", "J=6", "J=6, K=2")))

(ggplot(mtd_dose, mapping = aes(x = dose, y = pcs*100, color = method, group = method))+
    geom_line()+
    labs(y = "PCS", x = "Dose Level", color = "Method")+
    facet_wrap(vars(scenario), ncol = 2, scales = "free_x"))%>%
  ggsave(filename = "output/Figures/mtd_results_pcs_dose_fig.png", 
         width = 1400, height = 800, units = "px", 
         scale = 2)

(ggplot(mtd_dose, mapping = aes(x = dose, y = mse, color = method, group = method))+
    geom_line()+
    labs(y = "RMSE", x = "Dose Level", color = "Method")+
    facet_wrap(vars(scenario), ncol = 2, scales = "free_x"))%>%
  ggsave(filename = "output/Figures/mtd_results_mse_dose_fig.png", 
         width = 1400, height = 800, units = "px", 
         scale = 2)


#### Point Estimation ####

pe_results_overall <- pe %>%
  group_by(method, agents)%>%
  summarize(
    bias = sprintf(mean(bias, na.rm = TRUE), fmt = "%.3f"), 
    mse = sprintf(mean(mse, na.rm = TRUE), fmt = "%.3f"),
    bias_under = sprintf(mean(bias_under, na.rm = TRUE), fmt = "%.3f"), 
    bias_mtd = sprintf(mean(bias_mtd, na.rm = TRUE), fmt = "%.3f"), 
    bias_over = sprintf(mean(bias_over, na.rm = TRUE), fmt = "%.3f"),
    bias_adjacent = sprintf(mean(bias_adjacent, na.rm = TRUE), fmt = "%.3f"),.groups = "drop")%>%
  ungroup()

pe_results_D1 <- pe %>%
  group_by(method, agents, scenario, D1)%>%
  summarize(
    bias = sprintf(mean(bias, na.rm = TRUE), fmt = "%.3f"), 
    mse = sprintf(mean(mse, na.rm = TRUE), fmt = "%.3f"), .groups = "drop")%>%
  ungroup()%>%
  pivot_wider(id_cols = c(method, agents), names_from = D1, names_prefix = "J=", values_from = c(bias, mse))

pe_results_escalation <- pe %>%
  group_by(method, agents, escalation)%>%
  summarize(
    bias = sprintf(mean(bias, na.rm = TRUE), fmt = "%.3f"), 
    mse = sprintf(mean(mse, na.rm = TRUE), fmt = "%.3f"), .groups = "drop")%>%
  ungroup()%>%
  pivot_wider(id_cols = c(method, agents), names_from = escalation, values_from = c(bias, mse))

pe_results_bias <- pe_results_overall%>%
  select(!contains("mse"))%>%
  arrange(agents, method)%>%
  rename(Method = method, Agents = agents, ` ` = bias, `Under MTD`= bias_under, `MTD` = bias_mtd, `Over MTD` = bias_over, `Adjacent MTD` = bias_adjacent)%>%
  kbl(format = "latex", 
      booktabs = TRUE, 
      linesep = "", 
      escape = FALSE)%>%
  add_header_above(header = c(" " = 1, " " = 1, "Overall" = 1, "Location" = 4))%>%
  cat(file = "output/Tables/pe_results_bias.tex")


pe_results_mse <- pe_results_overall%>%
  select(!contains("bias"))%>%
  merge(pe_results_D1%>%select(!contains("bias")))%>%
  merge(pe_results_escalation%>%select(!contains("bias")))%>%
  arrange(agents, method)%>%
  rename(Method = method, Agents = agents, ` ` = mse)%>%
  rename_with(\(x)gsub(x, pattern = "mse_", replacement = ""))%>%
  kbl(format = "latex", 
      booktabs = TRUE, 
      linesep = "", 
      escape = FALSE)%>%
  add_header_above(header = c(" " = 1, " " = 1, "Overall" = 1, "By Scenario" = 3, "By Escalation" = 3))%>%
  cat(file = "output/Tables/pe_results_mse.tex")

# MSE Plot
(ggplot(pe, mapping = aes(x = method, y = mse, color = scenario)) + 
  geom_point(mapping = aes(shape = escalation, group = escalation), position = position_dodge(width = 0.5))+
  labs(y = "RMSE", x = "Method", shape = "Escalation", color = "Scenario")+
  lims(y = c(0, 0.19))+
  scale_shape_manual(values=c(15, 16, 17))+
  geom_vline(aes(xintercept = ifelse(0 < as.numeric(method) & as.numeric(method)<7, as.numeric(method)+0.5,NA)), color = "white", linewidth = 0.25) +
  theme(axis.text = element_text(size = 8), panel.grid.major.x = element_blank()))%>%
  ggsave(filename = "output/Figures/pe_results_mse_fig.png", 
         device = "png", units = "px",
         width = 1400, height = 700, scale = 1.8)

## By Dose Level
pe_dose <- pivot_longer(pe%>%
                          select(-mse,-bias, -bias_under, -bias_mtd, -bias_over, -bias_adjacent), 
                        cols = contains("_"), 
                        names_to = c(".value", "dose"),
                        names_pattern = "(mse|bias)_(.*)",
                        names_transform = list(dose = as.integer))%>%
  filter(dose <= D1*D2, mse > 0)%>%
  summarise(mse = mean(mse),
            bias = mean(bias), 
            .by = c(method, scenario, D1, D2, dose))%>%
  mutate(dose = factor(ifelse(D2 == 1, dose, paste0("(", ((dose-1) %% D1)+1, ",", ((dose-1) %/% D1) + 1, ")")), 
                       levels = c(1:6, paste0("(", rep(1:6, 3), ",", rep(1:3, each = 6),")"))),
         scenario = factor(scenario, levels = c("J=4", "J=4, K=3", "J=5", "J=5, K=3", "J=6", "J=6, K=2")))

(ggplot(pe_dose, mapping = aes(x = dose, y = mse, color = method, group = method))+
  geom_line()+
  labs(y = "RMSE", x = "Dose Level", color = "Method")+
  facet_wrap(vars(scenario), ncol = 2, scales = "free_x"))%>%
  ggsave(filename = "output/Figures/pe_results_mse_dose_fig.png", 
       width = 1400, height = 800, units = "px", 
       scale = 2)

(ggplot(pe_dose, mapping = aes(x = dose, y = bias, color = method, group = method))+
  geom_line()+
  labs(y = "Bias", x = "Dose Level", color = "Method")+
  facet_wrap(vars(scenario), ncol = 2, scales = "free_x"))%>%
  ggsave(filename = "output/Figures/pe_results_bias_dose_fig.png", 
         width = 1400, height = 800, units = "px", 
         scale = 2)

#### Interval Estimates ####
ci_results_overall <- ci %>%
  group_by(method, agents)%>%
  summarize(
    coverage = sprintf(mean(coverage, na.rm = TRUE), fmt = "%.1f"), 
    avg_length = sprintf(mean(avg_length, na.rm = TRUE), fmt = "%.2f"), .groups = "drop")%>%
  ungroup()

ci_results_D1 <- ci %>%
  group_by(method, agents, scenario, D1)%>%
  summarize(
    coverage = sprintf(mean(coverage, na.rm = TRUE), fmt = "%.1f"), 
    avg_length = sprintf(mean(avg_length, na.rm = TRUE), fmt = "%.2f"), .groups = "drop")%>%
  ungroup()%>%
  pivot_wider(id_cols = c(method, agents), names_from = D1, names_prefix = "J=", values_from = c(coverage, avg_length))

ci_results_escalation <- ci %>%
  group_by(method, agents, escalation)%>%
  summarize(
    coverage = sprintf(mean(coverage, na.rm = TRUE), fmt = "%.1f"), 
    avg_length = sprintf(mean(avg_length, na.rm = TRUE), fmt = "%.2f"), .groups = "drop")%>%
  ungroup()%>%
  pivot_wider(id_cols = c(method, agents), names_from = escalation, values_from = c(coverage, avg_length))

ci_results_coverage <- ci_results_overall%>%
  select(!contains("avg_length"))%>%
  merge(ci_results_D1%>%select(!contains("avg_length")))%>%
  merge(ci_results_escalation%>%select(!contains("avg_length")))%>%
  arrange(agents, method)%>%
  rename(Method = method, Agents = agents, ` ` = coverage)%>%
  rename_with(\(x)gsub(x, pattern = "coverage_", replacement = ""))%>%
  kbl(format = "latex", 
      booktabs = TRUE, 
      linesep = "", 
      escape = FALSE)%>%
  add_header_above(header = c(" " = 1, " " = 1, "Overall" = 1, "By Scenario" = 3, "By Escalation" = 3))%>%
  cat(file = "output/Tables/ci_results_coverage.tex")


ci_results_length <- ci_results_overall%>%
  select(!contains("coverage"))%>%
  merge(ci_results_D1%>%select(!contains("coverage")))%>%
  merge(ci_results_escalation%>%select(!contains("coverage")))%>%
  arrange(agents, method)%>%
  rename(Method = method, Agents = agents, ` ` = avg_length)%>%
  rename_with(\(x)gsub(x, pattern = "avg_length_", replacement = ""))%>%
  kbl(format = "latex", 
      booktabs = TRUE, 
      linesep = "", 
      escape = FALSE)%>%
  add_header_above(header = c(" " = 1, " " = 1, "Overall" = 1, "By Scenario" = 3, "By Escalation" = 3))%>%
  cat(file = "output/Tables/ci_results_length.tex")

# Coverage Plot
ci_plot <- (ggplot(ci%>%filter(n==30), mapping = aes(x = method, y = coverage, color = scenario)) + 
    geom_point(mapping = aes(shape = escalation, group = escalation), position = position_dodge(width = 0.5))+
    labs(y = "Coverage", x = "", shape = "Escalation", color = "Scenario")+
    scale_shape_manual(values=c(15, 16, 17))+
    ylim(y = c(50,100))+
    geom_vline(aes(xintercept = ifelse(0 < as.numeric(method) & as.numeric(method)<5, as.numeric(method)+0.5,NA)), color = "white", linewidth = 0.25) +
    theme(axis.text = element_text(size = 8), panel.grid.major.x = element_blank())) /
(ggplot(ci%>%filter(n==30), mapping = aes(x = method, y = avg_length, color = scenario)) + 
    geom_point(mapping = aes(shape = escalation, group = escalation), position = position_dodge(width = 0.5))+
    labs(y = "Average Length", x = "Method", shape = "Escalation", color = "Scenario")+
    scale_shape_manual(values=c(15, 16, 17))+
    geom_vline(aes(xintercept = ifelse(0 < as.numeric(method) & as.numeric(method)<5, as.numeric(method)+0.5,NA)), color = "white", linewidth = 0.25) +
    theme(axis.text = element_text(size = 8), panel.grid.major.x = element_blank()))+
plot_layout(guides = 'collect')

ggsave(ci_plot,
       filename = "output/Figures/ci_results_fig.png", 
       device = "png", units = "px",
       width = 1400, height = 1200, scale = 1.5)

## By Dose Level
ci_dose <- pivot_longer(ci%>%
                        select(-coverage,-avg_length), 
             cols = contains("_"), 
             names_to = c(".value", "dose"),
             names_pattern = "(coverage|avg_length)_(.*)",
             names_transform = list(dose = as.integer))%>%
            filter(dose <= D1*D2, avg_length > 0)%>%
            summarise(coverage = mean(coverage),
                      avg_length = mean(avg_length), 
                      .by = c(method, scenario, D1, D2, dose))%>%
            mutate(dose = factor(ifelse(D2 == 1, dose, paste0("(", ((dose-1) %% D1)+1, ",", ((dose-1) %/% D1) + 1, ")")), 
                                 levels = c(1:6, paste0("(", rep(1:6, 3), ",", rep(1:3, each = 6),")"))),
                   scenario = factor(scenario, levels = c("J=4", "J=4, K=3", "J=5", "J=5, K=3", "J=6", "J=6, K=2")))

(ggplot(ci_dose, mapping = aes(x = dose, y = coverage, color = method, group = method))+
  geom_line()+
  labs(y = "Coverage", x = "Dose Level", color = "Method")+
  facet_wrap(vars(scenario), ncol = 2, scales = "free_x"))%>%
  ggsave(filename = "output/Figures/ci_results_coverage_dose_fig.png", 
         width = 1400, height = 800, units = "px", 
         scale = 2)  


(ggplot(ci_dose, mapping = aes(x = dose, y = avg_length, color = method, group = method))+
  geom_line()+
  labs(y = "Average Length", x = "Dose Level", color = "Method")+
  facet_wrap(vars(scenario), ncol = 2, scales = "free_x"))%>%
  ggsave(filename = "output/Figures/ci_results_length_dose_fig.png", 
         width = 1400, height = 800, units = "px", 
         scale = 2)
