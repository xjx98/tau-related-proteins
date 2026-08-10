# ADNI CSF Proteomics NMF Pipeline and statistical analysis
# by Haifeng Chen

setwd("E:/2026Tau/NMF_removecov2")

pacman::p_load(readxl, writexl, tidyverse, NMF, uwot, scales, ggplot2, openxlsx, limma)
library(dplyr)
library(tableone)
library(ggplot2)

# NMF ANALYSIS
file_path <- "ADNI_CSF_Significant_Zscore281_2183.xlsx"
df <- read_excel(file_path)
protein_matrix_raw <- as.matrix(df[, 24:2206])
patient_ids <- df[[1]]
rownames(protein_matrix_raw) <- patient_ids
covariates_df <- df[, 1:23]
rownames(covariates_df) <- patient_ids
input_for_limma <- t(protein_matrix_raw)
design <- model.matrix(~ 1, data = covariates_df) 
age_vec <- as.numeric(covariates_df$Age)
gender_factor <- as.factor(covariates_df$Gender)
protein_corrected <- removeBatchEffect(input_for_limma, 
                                       batch = gender_factor, 
                                       covariates = age_vec,  
                                       design = design)
protein_pos <- protein_corrected - min(protein_corrected)
nmf_input <- t(apply(protein_pos, 1, function(x) {
  rescale(x, to = c(1, 2))
}))
# NMF
set.seed(123456)
estim_result <- nmf(nmf_input, rank = 2:10, nrun = 50, method = "brunet")
plot(estim_result)
target_rank <- 3
final_fit <- nmf(nmf_input, rank = target_rank, nrun = 100, method = "brunet", seed = 123456)
clusters <- predict(final_fit)
final_results <- data.frame(
  Patient_ID = patient_ids,
  Subtype = as.factor(clusters)
)
# NMF visualization
patient_scores <- coef(final_fit) # Rank x Samples
h_normalized <- t(patient_scores) / colSums(patient_scores)
umap_res <- umap(h_normalized, n_neighbors = 30, min_dist = 0.1, metric = "cosine")
final_results$UMAP1 <- umap_res[,1]
final_results$UMAP2 <- umap_res[,2]
ggplot(final_results, aes(x = UMAP1, y = UMAP2, color = Subtype)) +
  geom_point(size = 2, alpha = 0.7) + 
  stat_ellipse(aes(fill = Subtype), geom = "polygon", alpha = 0.1) +
  theme_bw() +
  labs(title = "NMF Subtypes (Covariate Corrected)", 
       subtitle = "Corrected for Age and Gender")									   
write.xlsx(final_results, "NMF_Corrected_Subtype_Results3.xlsx")


# Comparison among subtypes
clinical_raw <- df[, 1:23]
clinical_clean <- clinical_raw %>%
  dplyr::rename(ID = RID) %>%  
  mutate(
    ID = as.character(ID),
    Gender = factor(Gender, levels = c("Male", "Female")),
    APOE = factor(APOE4, levels = c(0, 1, 2), 
                  labels = c("Non-carrier", "e4-Hetero", "e4-Homo")),
    Dx = factor(Dx, levels = c("CN", "MCI", "Dementia"), ordered = TRUE),
    Age = as.numeric(Age),
    Education = as.numeric(Edu)
  )
subtype_info <- data.frame(
  ID = as.character(names(predict(final_fit))),
  Subtype = factor(predict(final_fit), labels = c("Subtype 1", "Subtype 2", "Subtype 3"))
)
final_analysis_df <- left_join(subtype_info, clinical_clean, by = "ID")
summary(final_analysis_df$Subtype)
vars_to_test <- c("Age", "Gender", "APOE", "Education", "Dx")
factors_vec <- c("Gender", "APOE", "Dx")
tab1 <- CreateTableOne(vars = vars_to_test, 
                       strata = "Subtype", 
                       data = final_analysis_df, 
                       factorVars = factors_vec)
					   tab1_printable <- print(tab1, 
                        nonnormal = c("Age", "Education"), 
                        exact = "Severity", 
                        printToggle = FALSE)
write.csv(tab1_printable, "Clinical_Comparison_by_Subtype.csv")
print(tab1_printable)
# p-tau181
ggboxplot(final_output, x = "NMF_Subtype", y = "PTAU", 
          fill = "NMF_Subtype", palette = "jco", 
          add = "jitter", alpha = 0.5) +
  stat_compare_means(method = "anova") + 
  stat_compare_means(comparisons = list(c("1", "2"), c("2", "3"), c("1", "3")), 
                     label = "p.signif") + 
  labs(title = "CSF p-tau Levels across NMF Subtypes",
       subtitle = "Testing if molecular subtypes reflect Tau burden intensity",
       y = "CSF p-tau (pg/mL)", x = "NMF Subtype") +
  theme_minimal()
# Abeta 42
ggboxplot(final_output, x = "NMF_Subtype", y = "ABETA42", 
          fill = "NMF_Subtype", palette = "jco", 
          add = "jitter", alpha = 0.5) +
  stat_compare_means(method = "anova") + 
  stat_compare_means(comparisons = list(c("1", "2"), c("2", "3"), c("1", "3")), 
                     label = "p.signif") + 
  labs(title = "CSF Abeta42 Levels across NMF Subtypes",
       subtitle = "Testing if molecular subtypes reflect Abeta42 burden intensity",
       y = "CSF Abeta42 (pg/mL)", x = "NMF Subtype") +
  theme_minimal()


# Prepare for longitudinal analysis
library(readxl)
library(dplyr)
library(lubridate)
library(openxlsx)
adni_merge <- read_excel("ADNIMERGE_02Jan2025.xlsx")
nmf_data <- read_excel("ADNI_CSF_Significant_281_2183.xlsx")
adni_clean <- adni_merge %>%
  filter(!is.na(RID), !is.na(AGE)) %>%
  select(RID, VISCODE, Dx, CDRGLOBAL, AGE) %>%
  arrange(RID, AGE)
# function
get_survival_info_by_age <- function(target_rid) {  
  patient_history <- adni_clean %>% filter(RID == target_rid)
  res <- data.frame(
    RID = target_rid,
    Baseline_Status = NA, Status_Event = 0, Status_Time_To_Event = 0,
    Baseline_CDR = NA, CDR_Event = 0, CDR_Time_To_Event = 0
  )
  if(nrow(patient_history) == 0) return(res)
  base_age <- min(patient_history$AGE)
  dx_history <- patient_history %>% filter(!is.na(Dx))
  if (nrow(dx_history) >= 1) {
    base_dx_rec <- dx_history %>% filter(AGE == min(AGE)) %>% slice(1)
    res$Baseline_Status <- base_dx_rec$Dx
    res$Status_Time_To_Event <- max(dx_history$AGE) - base_age
    prog_map <- list("CN" = c("MCI", "Dementia"), "MCI" = c("Dementia"), "Dementia" = c())
    targets <- unlist(prog_map[res$Baseline_Status])
    event_dx <- dx_history %>% 
      filter(AGE > base_dx_rec$AGE, Dx %in% targets) %>% 
      slice(1)
    if (nrow(event_dx) > 0) {
      res$Status_Event <- 1
      res$Status_Time_To_Event <- event_dx$AGE - base_age
    }
  }
  
  cdr_history <- patient_history %>% filter(!is.na(CDRGLOBAL))
  if (nrow(cdr_history) >= 1) {
    base_cdr_rec <- cdr_history %>% filter(AGE == min(AGE)) %>% slice(1)
    res$Baseline_CDR <- base_cdr_rec$CDRGLOBAL
    res$CDR_Time_To_Event <- max(cdr_history$AGE) - base_age
    event_cdr <- cdr_history %>% 
      filter(AGE > base_cdr_rec$AGE, CDRGLOBAL >= (res$Baseline_CDR + 0.5)) %>% 
      slice(1)
    if (nrow(event_cdr) > 0) {
      res$CDR_Event <- 1
      res$CDR_Time_To_Event <- event_cdr$AGE - base_age
    }
  }
  return(res)
}
message("正在基于年龄差值计算生存时间...")
survival_results <- do.call(rbind, lapply(unique(nmf_data$RID), get_survival_info_by_age))
part1 <- nmf_data[, 1:24]
part_protein <- nmf_data[, 25:ncol(nmf_data)]
final_output <- part1 %>%
  left_join(survival_results, by = "RID") %>%
  bind_cols(part_protein)
write.xlsx(final_output, "nmf_positive_with_KM_AGE_based.xlsx")


# K-M analysis
library(survival)
library(survminer)
library(openxlsx)
# Diagnosis
final_output <- read_excel("nmf_positive_with_KM_AGE_based.xlsx")
km_data <- final_output %>%
  filter(Status_Time_To_Event > 0) %>%
  filter(Baseline_Status == "MCI")
fit_mci <- survfit(Surv(Status_Time_To_Event, Status_Event) ~ NMF_Subtype, data = km_data)
log_rank_test <- survdiff(Surv(Status_Time_To_Event, Status_Event) ~ NMF_Subtype, data = km_data)
print(log_rank_test)
ggsurvplot(
  fit_mci,
  data = km_data,
  pval = TRUE,           
  pval.method = TRUE,  
  conf.int = FALSE,      
  risk.table = TRUE,       
  palette = c("#3B9AB2", "#F21A00", "#E1AF00"), 
  legend.labs = c("Subtype 1", "Subtype 2", "Subtype 3"),
  xlab = "Time (Years from Baseline)",
  ylab = "Progression-Free Probability (to Dementia)",
  title = "Comparison of AD Progression Risk Among NMF Subtypes (Baseline MCI)"
)
pairwise_survdiff(Surv(Status_Time_To_Event, Status_Event) ~ NMF_Subtype, data = km_data)

# CDR
km_cdr_data <- final_output %>%
  filter(CDR_Time_To_Event > 0) %>%
  filter(Baseline_CDR <= 0.5)
log_rank_cdr <- survdiff(Surv(CDR_Time_To_Event, CDR_Event) ~ NMF_Subtype, data = km_cdr_data)
print(log_rank_cdr)
fit_cdr <- survfit(Surv(CDR_Time_To_Event, CDR_Event) ~ NMF_Subtype, data = km_cdr_data)
ggsurvplot(
  fit_cdr,
  data = km_cdr_data,
  pval = TRUE,       
  pval.method = TRUE,
  risk.table = TRUE,      
  palette = c("#3B9AB2", "#F21A00", "#E1AF00"),
  xlab = "Years from Baseline",
  ylab = "CDR Progression-Free Probability",
  title = "Risk of CDR Increase (>= 0.5) by NMF Subtype",
  legend.labs = c("Subtype 1", "Subtype 2", "Subtype 3")
)
pairwise_results <- pairwise_survdiff(
  Surv(CDR_Time_To_Event, CDR_Event) ~ NMF_Subtype, 
  data = km_cdr_data,
  p.adjust.method = "BH" 
)
print(pairwise_results)
# function
compare_groups <- function(data) {
  subtypes <- sort(unique(data$NMF_Subtype))
  pairs <- combn(subtypes, 2, simplify = FALSE)
  results_list <- lapply(pairs, function(p) {
    pair_data <- data %>% filter(NMF_Subtype %in% p)
    sdiff <- survdiff(Surv(CDR_Time_To_Event, CDR_Event) ~ NMF_Subtype, data = pair_data)
    p_unadj <- 1 - pchisq(sdiff$chisq, length(sdiff$n) - 1)
    data.frame(
      Comparison = paste0("Subtype ", p[1], " vs ", p[2]),
      P_Unadjusted = p_unadj
    )
  })
  final_tab <- do.call(rbind, results_list)
  final_tab$P_Adjusted_BH <- p.adjust(final_tab$P_Unadjusted, method = "BH")
  return(final_tab)
}
comparison_table <- compare_groups(km_cdr_data)
print("Pairwise Comparison Table (CDR Progression):")
print(comparison_table)
write.xlsx(comparison_table, "KM_CDR_Pairwise_Comparison_Results.xlsx")


# Cox analysis
library(survival)
library(dplyr)
library(broom) 
library(openxlsx)
library(ggplot2)
analysis_df <- km_cdr_data %>%
  mutate(
    NMF_Subtype = as.factor(NMF_Subtype),
    NMF_Subtype = relevel(NMF_Subtype, ref = "2"), 
    Gender = as.factor(Gender) 
  ) %>%
  filter(!is.na(CDR_Time_To_Event), !is.na(CDR_Event))
uni_cox <- coxph(Surv(CDR_Time_To_Event, CDR_Event) ~ NMF_Subtype, data = analysis_df)
uni_tab <- tidy(uni_cox, exponentiate = TRUE, conf.int = TRUE) %>%
  filter(grepl("NMF_Subtype", term)) %>%
  dplyr::select(term, estimate, conf.low, conf.high, p.value) %>%
  mutate(Model = "Unadjusted")
multi_cox <- coxph(Surv(CDR_Time_To_Event, CDR_Event) ~ NMF_Subtype + 
                     Age + Gender + Edu + APOE4, data = analysis_df)
multi_tab <- tidy(multi_cox, exponentiate = TRUE, conf.int = TRUE) %>%
  filter(grepl("NMF_Subtype", term)) %>%
  dplyr::select(term, estimate, conf.low, conf.high, p.value) %>%
  mutate(Model = "Adjusted (Age, Gender, Edu, APOE)")
final_cox_table <- rbind(uni_tab, multi_tab) %>%
  mutate(
    HR_95CI = sprintf("%.2f (%.2f-%.2f)", estimate, conf.low, conf.high),
    P_value = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))
  ) %>%
  dplyr::select(Model, term, HR_95CI, P_value)
print("Cox Regression Summary Table:")
print(final_cox_table)
write.xlsx(final_cox_table, "Cox_Regression_Results_Comparison.xlsx") 
# visualization1
plot_data <- plot_data %>% filter(!is.na(HR))
ggplot(plot_data, aes(x = HR, y = Subtype, color = Model, group = Model)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_pointrange(aes(xmin = Lower, xmax = Upper), 
                  position = position_dodge(width = 0.6)) +
  geom_text(aes(label = sprintf("%.2f", HR)), 
            position = position_dodge(width = 0.6), 
            vjust = -1.2, show.legend = FALSE, size = 3.5) +
  scale_x_log10(expand = expansion(mult = c(0.1, 0.3))) + # 给右侧留出空间
  theme_minimal()
# visualization2
get_cox_res <- function(ref_group) {
  df_tmp <- analysis_df %>% mutate(NMF_Subtype = relevel(as.factor(NMF_Subtype), ref = ref_group), Gender = as.factor(Gender))
  model <- coxph(Surv(CDR_Time_To_Event, CDR_Event) ~ NMF_Subtype + Age + Gender + Edu + APOE4, data = df_tmp)
  tidy(model, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(grepl("NMF_Subtype", term)) %>%
    mutate(Ref = paste0("Ref: Subtype ", ref_group))
}
res_ref2 <- get_cox_res("2")
res_ref3 <- get_cox_res("3") %>% filter(term == "NMF_Subtype1")
all_comparisons <- rbind(res_ref2, res_ref3) %>%
  mutate(
    Comparison = case_when(
      Ref == "Ref: Subtype 2" & term == "NMF_Subtype1" ~ "Subtype 1 vs 2",
      Ref == "Ref: Subtype 2" & term == "NMF_Subtype3" ~ "Subtype 3 vs 2",
      Ref == "Ref: Subtype 3" & term == "NMF_Subtype1" ~ "Subtype 1 vs 3"
    ),
    Sig = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01 ~ "**",
      p.value < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )
  
# Cox (Adjusted)
get_all_cox <- function(data, ref_group) {
  df_tmp <- data %>% mutate(NMF_Subtype = relevel(as.factor(NMF_Subtype), ref = ref_group), Gender = as.factor(Gender))
  uni_model <- coxph(Surv(CDR_Time_To_Event, CDR_Event) ~ NMF_Subtype, data = df_tmp)
  uni_res <- tidy(uni_model, exponentiate = TRUE, conf.int = TRUE) %>% mutate(Model = "Unadjusted")
  multi_model <- coxph(Surv(CDR_Time_To_Event, CDR_Event) ~ NMF_Subtype + Age + Gender + Edu + APOE4, data = df_tmp)
  multi_res <- tidy(multi_model, exponentiate = TRUE, conf.int = TRUE) %>% mutate(Model = "Adjusted (Age, Sex, Edu, APOE)")
  rbind(uni_res, multi_res) %>% filter(grepl("NMF_Subtype", term))
}
res_ref2_all <- get_all_cox(analysis_df, "2") 
res_ref3_all <- get_all_cox(analysis_df, "3") %>% filter(term == "NMF_Subtype1")
plot_final <- rbind(
  res_ref2_all %>% mutate(Comparison = case_when(term == "NMF_Subtype1" ~ "Subtype 1 vs 2",
                                                 term == "NMF_Subtype3" ~ "Subtype 3 vs 2")),
  res_ref3_all %>% mutate(Comparison = "Subtype 1 vs 3")
) %>%
  dplyr::rename(HR = estimate, Lower = conf.low, Upper = conf.high) %>%
  mutate(
    Comparison = factor(Comparison, levels = c("Subtype 1 vs 3", "Subtype 3 vs 2", "Subtype 1 vs 2")),
    Model = factor(Model, levels = c("Unadjusted", "Adjusted (Age, Sex, Edu, APOE)"))
  ) 
ggplot(plot_final, aes(x = HR, y = Comparison, color = Model, group = Model)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_pointrange(aes(xmin = Lower, xmax = Upper), 
                  position = position_dodge(width = 0.6), 
                  size = 0.7) +
  geom_text(aes(label = sprintf("%.2f", HR)), 
            position = position_dodge(width = 0.6), 
            vjust = -1.6, size = 3.2, show.legend = FALSE, fontface = "bold") +
  geom_text(aes(label = case_when(
    p.value < 0.001 ~ "***",
    p.value < 0.01 ~ "**",
    p.value < 0.05 ~ "*",
    TRUE ~ "ns"
  )), 
  position = position_dodge(width = 0.6), 
  vjust = 2.2, size = 3, show.legend = FALSE) +
  scale_color_manual(values = c("Unadjusted" = "#3B9AB2", "Adjusted (Age, Sex, Edu, APOE)" = "#F21A00")) +
  scale_x_log10(expand = expansion(mult = c(0.1, 0.4)), breaks = c(1, 1.5, 2, 3)) +
  coord_cartesian(xlim = c(0.8, 4)) +
  labs(title = "Hazard Ratios for Clinical Progression",
       subtitle = "Independent Prognostic Value Across Subtype Comparisons",
       x = "Hazard Ratio (95% CI, Log Scale)", y = "", color = "Model Analysis") +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    axis.text.y = element_text(size = 12, face = "bold", color = "black"),
    axis.title.x = element_text(size = 10, margin = margin(t = 10)),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey40"),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = "grey95")
  )


# LMM
# preprocession
library(readxl)
library(lme4)
library(lmerTest)
library(dplyr)
library(ggplot2)
library(broom.mixed)
library(effects)
library(patchwork)

df_lmm <- read_excel("excel_C_Longitudinal_with_Subtypes.xlsx")
df_lmm <- df_lmm %>%
  mutate(
    RID = as.factor(RID),
    NMF_Subtype = as.factor(NMF_Subtype),
    Gender = as.factor(Gender),
    APOE = as.factor(APOE4)
  )
cognitive_domains <- c("MMSE", "mPACCdigit",
                       "ADNI_MEM", "ADNI_EF",
                       "ADNI_LAN", "ADNI_VS")  
all_models <- list()
all_comparisons <- list()					   
for (domain in cognitive_domains) {
  cat("Processing cognitive domain:", domain, "\n")
  df_ref2 <- df_lmm %>% mutate(NMF_Subtype = relevel(NMF_Subtype, ref = "2"))
  f2 <- as.formula(paste0(domain, " ~ Years_bl * NMF_Subtype + AGE_bl + Gender + Edu + APOE + (1 + Years_bl | RID)"))
  fit2 <- lmer(f2, data = df_ref2, control = lmerControl(optimizer = "bobyqa"))
  all_models[[domain]] <- fit2 
  res2 <- tidy(fit2, conf.int = TRUE) %>%
    filter(grepl("Years_bl:NMF_Subtype", term)) %>%
    mutate(Domain = domain, 
           Comparison = ifelse(term == "Years_bl:NMF_Subtype1", "Subtype 1 vs 2", "Subtype 3 vs 2"))
  df_ref3 <- df_lmm %>% mutate(NMF_Subtype = relevel(NMF_Subtype, ref = "3"))
  f3 <- as.formula(paste0(domain, " ~ Years_bl * NMF_Subtype + AGE_bl + Gender + Edu + APOE + (1 + Years_bl | RID)"))
  fit3 <- lmer(f3, data = df_ref3, control = lmerControl(optimizer = "bobyqa"))
  res3 <- tidy(fit3, conf.int = TRUE) %>%
    filter(term == "Years_bl:NMF_Subtype1") %>%
    mutate(Domain = domain, Comparison = "Subtype 1 vs 3")
  all_comparisons[[domain]] <- rbind(res2, res3)
}
plot_data_forest <- bind_rows(all_comparisons) %>%
  mutate(Comparison = factor(Comparison, levels = c("Subtype 1 vs 2", "Subtype 3 vs 2", "Subtype 1 vs 3")))
p_forest <- ggplot(plot_data_forest, aes(x = estimate, y = Domain, color = Comparison)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_pointrange(aes(xmin = conf.low, xmax = conf.high), 
                  position = position_dodge(width = 0.7), size = 0.6) +
  scale_color_manual(values = c("Subtype 1 vs 2" = "#F21A00", 
                                "Subtype 3 vs 2" = "#3B9AB2", 
                                "Subtype 1 vs 3" = "#EBCC2A")) +
  labs(title = "Annual Slope Differences",
       subtitle = "Estimate < 0",
       x = "Estimate ± 95% CI", y = "") +
  theme_bw() +
  theme(legend.position = "bottom", plot.title = element_text(hjust = 0.5, face = "bold"))
print(p_forest)
# visualization
plot_traj_internal <- function(model, title) {
  eff_df <- as.data.frame(effect("Years_bl:NMF_Subtype", model))
  ggplot(eff_df, aes(x = Years_bl, y = fit, color = NMF_Subtype, fill = NMF_Subtype)) +
    geom_line(size = 1) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.15, color = NA) +
    scale_color_manual(values = c("1" = "#F21A00", "2" = "#3B9AB2", "3" = "#EBCC2A")) +
    scale_fill_manual(values = c("1" = "#F21A00", "2" = "#3B9AB2", "3" = "#EBCC2A")) +
    labs(title = title, x = "随访年数", y = "预测得分") +
    theme_classic(base_size = 9) +
    theme(legend.position = "none", plot.title = element_text(hjust = 0.5, size = 10, face = "bold"))
}
traj_plots <- list()
for (domain in cognitive_domains) {
  traj_plots[[domain]] <- plot_traj_internal(all_models[[domain]], domain)
}
p_traj_combined <- (traj_plots[[1]] | traj_plots[[2]] | traj_plots[[3]] | traj_plots[[4]]) /
  (traj_plots[[5]] | traj_plots[[6]] | traj_plots[[7]] | traj_plots[[8]]) +
  plot_layout(guides = 'collect') & 
  theme(legend.position = "bottom")
print(p_traj_combined)
write.csv(plot_data_forest, "LMM_Full_Comparisons_Results.csv", row.names = FALSE)
ggsave("Forest_Plot_Cognitive_Decline.pdf", p_forest, width = 10, height = 7)
ggsave("Trajectory_Plots_Combined.pdf", p_traj_combined, width = 14, height = 8)


# GO analysis
pacman::p_load(NMF, clusterProfiler, org.Hs.eg.db, tidyverse, writexl, ggplot2)
basis_mat <- basis(final_fit)
colnames(basis_mat) <- c("Subtype1_Drivers", "Subtype2_Drivers", "Subtype3_Drivers")
driver_list <- lapply(1:ncol(basis_mat), function(i) {
  top_prots <- rownames(basis_mat)[order(basis_mat[, i], decreasing = TRUE)][1:500]
  return(top_prots)
})
names(driver_list) <- colnames(basis_mat)
lapply(driver_list, length)
driver_entrez <- lapply(driver_list, function(x) {
  gene_conv <- bitr(x, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  return(gene_conv$ENTREZID)
})
ck_drivers <- compareCluster(geneCluster = driver_entrez, 
                             fun = "enrichGO", 
                             OrgDb = org.Hs.eg.db, 
                             ont = "BP", 
                             pAdjustMethod = "BH",
                             qvalueCutoff = 0.05,
                             readable = TRUE)
ck_drivers_sim <- simplify(ck_drivers, cutoff = 0.7, by = "p.adjust", select_fun = min)
p_drivers <- dotplot(ck_drivers_sim, showCategory = 10) +
  labs(title = "Biological Drivers of NMF Subtypes",
       subtitle = "Top 500 Weighted Proteins per Subtype",
       x = "Molecular Subtype",
       y = "Biological Process") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
print(p_drivers)	
ggsave("NMF_Top1000_Drivers_Enrichment.pdf", p_drivers, width = 11, height = 13)
write_xlsx(as.data.frame(ck_drivers_sim), "NMF_Top500_Drivers_GO_Results.xlsx")	
driver_df <- as.data.frame(do.call(cbind, driver_list))
write_xlsx(driver_df, "NMF_Top1000_Driver_Protein_Lists.xlsx")


# PSR analysis
pacman::p_load(tidyverse, ggplot2, ggpubr, clusterProfiler, readxl, writexl)
df_protein_raw <- read_excel("ADNI_CSF_Significant_Zscore281_2183.xlsx")
df_nmf_labels <- read_excel("NMF_Corrected_Subtype_Results3.xlsx") %>%
  dplyr::select(RID, NMF_Subtype) %>%
  mutate(NMF_Subtype = as.factor(NMF_Subtype))
df_zscore <- df_protein_raw
extract_pathway_genes <- function(enrich_obj, term_name) {
  res_df <- as.data.frame(enrich_obj)
  target_row <- res_df %>% 
    filter(tolower(Description) == tolower(term_name))
  if (nrow(target_row) == 0) {
    warning(paste("未在富集结果中找到通路:", term_name))
    return(NULL)
  }
  genes <- target_row$geneID %>% 
    strsplit("/") %>% 
    unlist() %>% 
    unique()
  return(genes)
}  
pathway_list <- list(
  Protein_Folding = extract_pathway_genes(ck_drivers_sim, "protein folding"),
  Synapse_Assembly = extract_pathway_genes(ck_drivers_sim, "synapse assembly")
)
pathway_list <- compact(pathway_list)
df_scores <- df_zscore %>% dplyr::select(RID, NMF_Subtype)
for (pathway_name in names(pathway_list)) {
  genes <- pathway_list[[pathway_name]]
  present_genes <- intersect(genes, colnames(df_zscore))
  if(length(present_genes) > 0) {
    message(paste("path", pathway_name, ":", length(present_genes), "proteins"))
    df_scores[[pathway_name]] <- rowMeans(df_zscore[, present_genes], na.rm = TRUE)
  } else {
    warning(paste("warning：", pathway_name, "no proteins！"))
  }
}
# visualization
plot_data <- df_scores %>%
  pivot_longer(cols = intersect(names(pathway_list), colnames(df_scores)), 
               names_to = "Pathway", values_to = "Score")
p_compare <- ggboxplot(plot_data, x = "NMF_Subtype", y = "Score",
                       fill = "NMF_Subtype", facet.by = "Pathway",
                       palette = c("#3B9AB2", "#F21A00", "#E1AF00"), # 对应 Sub 1, 2, 3
                       add = "jitter", outlier.shape = NA) +
  stat_compare_means(label = "p.signif", method = "anova") + 
  labs(title = "Core Pathway Activity Scores by NMF Subtype",
       subtitle = "Calculated from Top 500 Driver Proteins",
       y = "Mean Z-score", x = "NMF Subtype") +
  theme_pubr() +
  theme(legend.position = "none")
print(p_compare)
write_xlsx(df_scores, "NMF_Subtype_Pathway_Scores_Final.xlsx")
# PSR comparesion
my_comparisons <- list( c("1", "2"), c("1", "3"), c("2", "3") )
p_ratio_annotated <- ggboxplot(df_ratio, x = "NMF_Subtype", y = "Stress_Repair_Ratio",
                               fill = "NMF_Subtype", 
                               palette = c("#3B9AB2", "#F21A00", "#E1AF00"), 
                               add = "jitter", 
                               outlier.shape = NA) +
  stat_compare_means(method = "anova", label.y = max(df_ratio$Stress_Repair_Ratio) * 1.3) +
  stat_compare_means(comparisons = my_comparisons, 
                     method = "t.test", 
                     label = "p.signif",
                     step.increase = 0.12) +
  labs(title = "Stress-to-Repair Ratio Across Subtypes",
       subtitle = "Ratio = Normalized(Protein Folding) / Normalized(Synapse Assembly)",
       y = "Imbalance Ratio (Stress / Repair)",
       x = "NMF Subtype") +
  theme_minimal() +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5))
print(p_ratio_annotated)
ggsave("Stress_Repair_Ratio_Comparison.png", p_ratio_annotated, width = 7, height = 8, dpi = 300)
write_csv(df_ratio, "NMF_Subtype_Stress_Repair_Ratio.csv")

  
# PSR Optimal Cutpoint
pacman::p_load(tidyverse, pROC, ggplot2, ggalluvial, patchwork, readxl)
df_ratio <- read_excel("nmf_positive_with_KM_AGE_based_with_Stress_Repair_Ratio.xlsx")
df_roc_prep <- df_ratio %>%
  mutate(Is_Subtype1 = if_else(NMF_Subtype == 1, 1, 0)) %>%
  drop_na(Stress_Repair_Ratio, Is_Subtype1)
roc_res <- roc(df_roc_prep$Is_Subtype1, df_roc_prep$Stress_Repair_Ratio, quiet = TRUE)
best_coords <- coords(roc_res, "best", ret = c("threshold", "specificity", "sensitivity"))
threshold <- best_coords$threshold
p_left_roc <- ggroc(roc_res, colour = "#F21A00", size = 1.2) +
  geom_abline(slope = 1, intercept = 1, linetype = "dashed", color = "grey") +
  annotate("text", x = 0.4, y = 0.2, label = paste0("AUC = ", round(auc(roc_res), 3)), size = 5) +
  annotate("point", x = best_coords$specificity, y = best_coords$sensitivity, color = "blue", size = 3) +
  labs(title = "A: ROC Curve (Identifying Subtype 1)", 
       subtitle = paste0("Optimal Threshold = ", round(threshold, 3)),
       x = "Specificity", y = "Sensitivity") +
  theme_minimal() +
  coord_equal()
df_sankey <- df_ratio %>%
  mutate(
    Load_Status = if_else(Stress_Repair_Ratio >= threshold, "High Load", "Low Load"),
    NMF_Group = paste0("Subtype ", NMF_Subtype)
  ) %>%
  group_by(NMF_Group, Load_Status) %>%
  summarise(Freq = n(), .groups = 'drop')
p_right_sankey <- ggplot(df_sankey,
                         aes(y = Freq, axis1 = NMF_Group, axis2 = Load_Status)) +
  geom_alluvium(aes(fill = NMF_Group), width = 1/12) +
  geom_stratum(width = 1/8, fill = "white", color = "grey") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3.5) +
  scale_x_discrete(limits = c("NMF Subtype", "Ratio Load"), expand = c(.05, .05)) +
  scale_fill_manual(values = c("Subtype 1" = "#F21A00", 
                               "Subtype 2" = "#E1AF00", 
                               "Subtype 3" = "#3B9AB2")) +
  labs(title = "B: Distribution Mapping", 
       subtitle = "Subtype 1 -> High Load Alignment",
       y = "Number of Subjects") +
  theme_minimal() +
  theme(legend.position = "none")
final_plot <- p_left_roc + p_right_sankey + 
  plot_layout(widths = c(1, 1.2)) + 
  plot_annotation(title = "Molecular Signature of Fast Progressing Alzheimer's (Subtype 1)",
                  theme = theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5)))
print(final_plot)
ggsave("ROC_Sankey_Combined_Analysis.pdf", final_plot, width = 12, height = 6)  
				   
				   
# High and low PSR
pacman::p_load(readxl, lme4, lmerTest, dplyr, ggplot2, broom.mixed, effects, patchwork, openxlsx, survival, survminer)
df_km <- read_excel("nmf_positive_with_KM_AGE_based_with_Stress_Repair_Ratio.xlsx")
cutoff <- 1.06
df_proc <- df_km %>%
  mutate(
    Stress_Repair_Ratio = as.numeric(as.character(Stress_Repair_Ratio)),
    Load_Status = if_else(Stress_Repair_Ratio >= cutoff, "High Load", "Low Load"),
    Load_Status = factor(Load_Status, levels = c("Low Load", "High Load"))
  ) %>%
  drop_na(Load_Status)				  
# K-M
km_status_data <- df_proc %>%
  filter(Status_Time_To_Event > 0 & Baseline_Status == "MCI")
fit_status <- survfit(Surv(Status_Time_To_Event, Status_Event) ~ Load_Status, data = km_status_data)
p_status <- ggsurvplot(
  fit_status,
  data = km_status_data,
  pval = TRUE, pval.method = TRUE,
  risk.table = TRUE,
  conf.int = TRUE,        
  palette = c("#3B9AB2", "#F21A00"), 
  xlab = "Years from Baseline",
  ylab = "Dementia-Free Probability",
  title = paste0("MCI to Dementia Progression (Threshold = ", cutoff, ")"),
  legend.labs = c("Low Load", "High Load")
)
print(p_status)
km_cdr_data <- df_proc %>%
  filter(CDR_Time_To_Event > 0 & Baseline_CDR <= 0.5)
fit_cdr <- survfit(Surv(CDR_Time_To_Event, CDR_Event) ~ Load_Status, data = km_cdr_data)
p_cdr <- ggsurvplot(
  fit_cdr,
  data = km_cdr_data,
  pval = TRUE, pval.method = TRUE,
  risk.table = TRUE,
  conf.int = TRUE,
  palette = c("#3B9AB2", "#F21A00"),
  xlab = "Years from Baseline",
  ylab = "CDR Progression-Free Probability",
  title = paste0("Risk of CDR Increase (Threshold = ", cutoff, ")"),
  legend.labs = c("Low Load", "High Load")
)
print(p_cdr)
extract_stats <- function(model, data, name) {
  res <- summary(coxph(as.formula(model$call$formula), data = data))
  data.frame(
    Analysis = name,
    Threshold = cutoff,
    HR = res$conf.int[1],
    Lower_95 = res$conf.int[3],
    Upper_95 = res$conf.int[4],
    P_Value = res$logtest[3]
  )
}
final_stats <- rbind(
  extract_stats(fit_status, km_status_data, "MCI_to_Dementia"),
  extract_stats(fit_cdr, km_cdr_data, "CDR_Progression")
)
write.xlsx(final_stats, "Ratio_Load_Optimal_KM_Stats.xlsx")
print(final_stats)
# LMM
df_raw <- read_excel("excel_C_Longitudinal_with_Subtypes_AbetaTAU_StressRatio.xlsx")
df_lmm <- df_raw %>%
  mutate(
    RID = as.factor(RID),
    Gender = as.factor(Gender),
    APOE = as.factor(APOE4),
    Ratio_Val = as.numeric(as.character(Stress_Repair_Ratio)),
    Load_Status = if_else(Ratio_Val >= cutoff, "High Load", "Low Load"),
    Load_Status = factor(Load_Status, levels = c("Low Load", "High Load"))
  ) %>%
  filter(!is.na(Load_Status))

# 定义认知域
cognitive_domains <- c("MMSE", "mPACCdigit", 
                       "ADNI_MEM", "ADNI_EF",
                       "ADNI_LAN", "ADNI_VS")
all_models <- list()      
all_results <- list() 
for (domain in cognitive_domains) {
  cat("Processing cognitive domain:", domain, "\n")
  df_lmm[[domain]] <- as.numeric(as.character(df_lmm[[domain]]))
  f <- as.formula(paste0(domain, " ~ Years_bl * Load_Status + AGE_bl + Gender + Edu + APOE + (1 + Years_bl | RID)"))
  fit <- lmer(f, data = df_lmm, control = lmerControl(optimizer = "bobyqa"))
  all_models[[domain]] <- fit
  res <- tidy(fit, conf.int = TRUE) %>%
    filter(term == "Years_bl:Load_StatusHigh Load") %>%
    mutate(Domain = domain)
  all_results[[domain]] <- res
}
plot_data_forest <- bind_rows(all_results)
p_forest <- ggplot(plot_data_forest, aes(x = estimate, y = Domain)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_pointrange(aes(xmin = conf.low, xmax = conf.high), color = "#F21A00", size = 0.8) +
  labs(title = "Ratio 高负荷组的额外下降速率 (Slope Difference)",
       subtitle = "Estimate < 0 表示比 Low Load 组下降更快",
       x = "Annual Slope Difference (High vs Low Load)", y = "") +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))
print(p_forest)
plot_traj_internal <- function(model, title) {
  eff_df <- as.data.frame(effect("Years_bl:Load_Status", model))
  
  ggplot(eff_df, aes(x = Years_bl, y = fit, color = Load_Status, fill = Load_Status)) +
    geom_line(size = 1.2) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.15, color = NA) +
    scale_color_manual(values = c("Low Load" = "#3B9AB2", "High Load" = "#F21A00")) +
    scale_fill_manual(values = c("Low Load" = "#3B9AB2", "High Load" = "#F21A00")) +
    labs(title = title, x = "Years from Baseline", y = "Score") +
    theme_classic(base_size = 9) +
    theme(legend.position = "none", plot.title = element_text(hjust = 0.5, face = "bold"))
}
traj_plots <- list()
for (domain in cognitive_domains) {
  traj_plots[[domain]] <- plot_traj_internal(all_models[[domain]], domain)
}
p_traj_combined <- (traj_plots[[1]] | traj_plots[[2]] | traj_plots[[3]] | traj_plots[[4]]) /
  (traj_plots[[5]] | traj_plots[[6]] | traj_plots[[7]] | traj_plots[[8]]) +
  plot_layout(guides = 'collect') & 
  theme(legend.position = "bottom")					   
print(p_traj_combined)
write.xlsx(plot_data_forest, "LMM_Ratio_Threshold_Results.xlsx")
ggsave("Forest_Plot_Ratio_Load.pdf", p_forest, width = 8, height = 6)
ggsave("Trajectory_Plots_Ratio_Load.pdf", p_traj_combined, width = 14, height = 8)


# PSR and Abeta42
pacman::p_load(tidyverse, lme4, lmerTest, readxl, openxlsx, performance, ggpubr, optimx)
df_diag <- read_excel("excel_C_Longitudinal_with_Subtypes_AbetaTAU_StressRatio.xlsx")
df_diag <- df_diag %>%
  mutate(
    ABETA_Z = as.numeric(as.character(ABETA_Z)),
    Ratio_Z = as.numeric(as.character(Ratio_Z)),
    PTAU_Z  = as.numeric(as.character(PTAU_Z)),
    Years_bl = as.numeric(as.character(Years_bl))
  ) %>%
  filter(!is.na(ABETA_Z), !is.na(Ratio_Z))
cognitive_domains <- c("MMSE", "mPACCdigit","ADNI_MEM", "ADNI_EF","ADNI_LAN", "ADNI_VS")  
df_diag <- df_diag %>%
  mutate(across(all_of(cognitive_domains), ~as.numeric(as.character(.x))))
lmer_control <- lmerControl(optimizer = "optimx", optCtrl = list(method = "nlminb"))
df_baseline <- df_diag %>%
  group_by(RID) %>%
  filter(Years_bl == min(Years_bl, na.rm = TRUE)) %>%
  ungroup()

cor_val <- cor.test(df_baseline$ABETA_Z, df_baseline$Ratio_Z)
message(paste("r =", round(cor_val$estimate, 3), 
              ", P-value =", format.pval(cor_val$p.value)))  
p_cor <- ggplot(df_baseline, aes(x = ABETA_Z, y = Ratio_Z)) +
  geom_point(alpha = 0.5, color = "#3B9AB2") +
  geom_smooth(method = "lm", color = "#F21A00") +
  stat_cor(method = "pearson", label.x.npc = "left", label.y.npc = "bottom") +
  labs(title = "Baseline Collinearity: ABETA_Z vs Ratio_Z",
       x = "Standardized Abeta42 (Pathology)", y = "Standardized Ratio (Balance)") +
  theme_pubr()
print(p_cor)
mod_residual_extract <- lm(Ratio_Z ~ ABETA_Z, data = df_diag)
df_diag$Ratio_Pure <- residuals(mod_residual_extract)
vif_master_list <- list()
residual_master_list <- list()		
for (domain in cognitive_domains) {
  message(paste("正在深度诊断认知域:", domain))
  f_vif <- as.formula(paste(domain, "~ (ABETA_Z + Ratio_Z + PTAU_Z) * Years_bl + AGE_bl + Gender + Edu + APOE4 + (1 + Years_bl | RID)"))
  try({
    m_vif <- lmer(f_vif, data = df_diag, control = lmer_control)
    vif_res <- as.data.frame(check_collinearity(m_vif))
    vif_res$Domain <- domain
    vif_master_list[[domain]] <- vif_res
    f_pure <- as.formula(paste(domain, "~ Ratio_Pure * Years_bl + AGE_bl + Gender + Edu + APOE4 + (1 + Years_bl | RID)"))
    m_pure <- lmer(f_pure, data = df_diag, control = lmer_control)
    summ_p <- summary(m_pure)$coefficients
    row_idx <- grep("Ratio_Pure:Years_bl", rownames(summ_p))
    
    res_entry <- data.frame(
      Domain = domain,
      Estimate_RatioPure_Interaction = summ_p[row_idx, "Estimate"],
      StdError = summ_p[row_idx, "Std. Error"],
      T_stat = summ_p[row_idx, "t value"],
      P_value = summ_p[row_idx, "Pr(>|t|)"]
    )
    residual_master_list[[domain]] <- res_entry
  }, silent = FALSE)
}
final_vif_df <- bind_rows(vif_master_list)
final_residual_df <- bind_rows(residual_master_list) %>%
  mutate(Significant_Independent = ifelse(P_value < 0.05, "YES", "no"))
write.xlsx(list("VIF_Diagnostics" = final_vif_df, 
                "Residual_Independent_Test" = final_residual_df), 
           "StressRatio_Independency_Diagnostic.xlsx")
print(final_residual_df)
	  