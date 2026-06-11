# TPS vs NFB clinical analysis
# Reproduces core descriptive, paired pre/post, mixed-model contrast, and figure
# outputs from the cleaned long clinical dataset.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
  library(lmerTest)
  library(emmeans)
  library(ggplot2)
})

root <- normalizePath(file.path("..", ".."), winslash = "/", mustWork = TRUE)
data_file <- file.path(root, "clinical stats", "TPS_processed_final.csv")
out_dir <- file.path(root, "outputs", "clinical_analysis")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

variable_lookup <- tibble::tribble(
  ~Variable, ~Family, ~Label,
  "Conners_D'", "Conners CPT", "CPT d prime",
  "Conners_Commissions", "Conners CPT", "CPT Commission Errors",
  "Conners_Omissions", "Conners CPT", "CPT Omission Errors",
  "Conners_Hrt", "Conners CPT", "CPT Hit Reaction Time",
  "Conners_Hrtsd", "Conners CPT", "CPT HRT SD",
  "Conners_Variability", "Conners CPT", "CPT RT Variability",
  "Conners_Hrtblockchange", "Conners CPT", "CPT HRT Block Change",
  "Conners_Hrtisichange", "Conners CPT", "CPT HRT ISI Change",
  "Conners_Perseverations", "Conners CPT", "CPT Perseveration",
  "Acs", "Subjective-report scales", "Attentional Control Scale",
  "Ghq-12", "Subjective-report scales", "GHQ-12 (General Health Questionnaire)",
  "Gos", "Subjective-report scales", "GOS (Goal Orientation Scale)",
  "Hads_A", "Subjective-report scales", "HADS-Anxiety",
  "Hads_D", "Subjective-report scales", "HADS-Depression",
  "Rse", "Subjective-report scales", "Rosenberg Self-Esteem Scale",
  "Scs", "Subjective-report scales", "Social Connectedness Scale-Revised",
  "Stroop_Time_Dots", "Other cognitive tests", "Stroop Inference Index",
  "Stroop_Time_Colors", "Other cognitive tests", "Stroop Time, Color Trials",
  "Stroop_Time_Words", "Other cognitive tests", "Stroop Time, Word Trials",
  "Ctt_Time_1", "Other cognitive tests", "CTT Time, Trial 1",
  "Ctt_Time_2", "Other cognitive tests", "CTT Time, Trial 2",
  "N-Back_Accuracy", "Other cognitive tests", "N-Back Accuracy",
  "N-Back_Rt", "Other cognitive tests", "N-Back Reaction Time"
)

clinical <- read_csv(data_file, show_col_types = FALSE) |>
  filter(!is.na(Gp), Variable %in% variable_lookup$Variable) |>
  mutate(
    Subject = factor(Tps_Id),
    Group = factor(Gp, levels = c("n", "c", "t"), labels = c("NFB", "Control", "TPS")),
    Timepoint = factor(Timepoint, levels = c("Baseline", "Post", "Fu1", "Fu2", "Fu3"))
  ) |>
  left_join(variable_lookup, by = "Variable")

desc <- clinical |>
  filter(!is.na(Value)) |>
  group_by(Family, Variable, Label, Group, Timepoint) |>
  summarise(
    n = n(),
    mean = mean(Value),
    sd = sd(Value),
    sem = sd / sqrt(n),
    .groups = "drop"
  )

write_csv(desc, file.path(out_dir, "clinical_descriptives_mean_sd_sem.csv"))

paired_test <- function(dat) {
  wide <- dat |>
    filter(Timepoint %in% c("Baseline", "Post")) |>
    select(Subject, Value, Timepoint) |>
    pivot_wider(names_from = Timepoint, values_from = Value) |>
    filter(!is.na(Baseline), !is.na(Post))

  if (nrow(wide) < 3) {
    return(tibble(n_pairs = nrow(wide), mean_change = NA_real_, t = NA_real_, df = NA_real_, p = NA_real_))
  }

  tt <- t.test(wide$Post, wide$Baseline, paired = TRUE)
  tibble(
    n_pairs = nrow(wide),
    mean_change = mean(wide$Post - wide$Baseline),
    t = unname(tt$statistic),
    df = unname(tt$parameter),
    p = tt$p.value
  )
}

within_prepost <- clinical |>
  filter(Timepoint %in% c("Baseline", "Post")) |>
  group_by(Family, Variable, Label, Group) |>
  group_modify(~ paired_test(.x)) |>
  ungroup() |>
  group_by(Family, Group) |>
  mutate(q_fdr = p.adjust(p, method = "BH")) |>
  ungroup()

write_csv(within_prepost, file.path(out_dir, "clinical_within_group_prepost_paired_t.csv"))

fit_contrasts <- function(dat) {
  dat <- dat |> filter(!is.na(Value), Timepoint %in% c("Baseline", "Fu1", "Fu2", "Fu3"))
  if (n_distinct(dat$Subject) < 8 || n_distinct(dat$Group) < 2 || n_distinct(dat$Timepoint) < 2) {
    return(tibble())
  }

  mod <- tryCatch(
    lmer(Value ~ Group * Timepoint + (1 | Subject), data = dat, REML = TRUE),
    error = function(e) NULL
  )
  if (is.null(mod)) return(tibble())

  between <- emmeans(mod, ~ Group | Timepoint) |>
    pairs(adjust = "tukey") |>
    summary() |>
    as_tibble() |>
    transmute(
      Type = "Between",
      Contrast = paste(Timepoint, contrast),
      estimate, SE, df, t.ratio, raw_p = p.value
    )

  within <- emmeans(mod, ~ Timepoint | Group) |>
    contrast(method = "trt.vs.ctrl", ref = 1, adjust = "dunnettx") |>
    summary() |>
    as_tibble() |>
    transmute(
      Type = "Within",
      Contrast = paste(Group, contrast),
      estimate, SE, df, t.ratio, raw_p = p.value
    )

  bind_rows(between, within)
}

lmm_contrasts <- clinical |>
  group_by(Family, Variable, Label) |>
  group_modify(~ fit_contrasts(.x)) |>
  ungroup() |>
  group_by(Family, Type) |>
  mutate(p_adj_fdr = p.adjust(raw_p, method = "BH")) |>
  ungroup()

write_csv(lmm_contrasts, file.path(out_dir, "clinical_lmm_followup_contrasts.csv"))

plot_data <- desc |>
  filter(
    Timepoint %in% c("Baseline", "Post"),
    Family %in% c("Conners CPT", "Subjective-report scales")
  ) |>
  mutate(
    Timepoint = factor(Timepoint, levels = c("Baseline", "Post")),
    Group = factor(Group, levels = c("NFB", "Control", "TPS"))
  )

write_csv(plot_data, file.path(out_dir, "clinical_figures_1_2_plot_data.csv"))

plot_panel <- function(dat) {
  ggplot(dat, aes(Timepoint, mean, color = Group, shape = Group, group = Group)) +
    geom_line(linewidth = 0.45, position = position_dodge(width = 0.18)) +
    geom_point(size = 1.5, position = position_dodge(width = 0.18)) +
    geom_errorbar(aes(ymin = mean - sem, ymax = mean + sem),
      width = 0.05, linewidth = 0.35, color = "black",
      position = position_dodge(width = 0.18)
    ) +
    scale_color_manual(values = c("NFB" = "#F8766D", "Control" = "#00BA38", "TPS" = "#619CFF")) +
    scale_shape_manual(values = c("NFB" = 16, "Control" = 17, "TPS" = 15)) +
    scale_y_continuous(labels = scales::label_number(accuracy = 1, big.mark = "")) +
    labs(title = unique(dat$Label), x = "Timepoint", y = "Mean ± SEM") +
    theme_classic(base_size = 9) +
    theme(
      plot.title = element_text(size = 10, hjust = 0),
      axis.title = element_text(face = "bold"),
      legend.position = "bottom",
      legend.title = element_blank()
    )
}

save_family_figure <- function(family, file_name, ncol) {
  panels <- plot_data |>
    filter(Family == family) |>
    (\(x) split(x, x$Label))() |>
    map(plot_panel)

  png(file.path(out_dir, file_name), width = 3300, height = 2550, res = 300)
  print(patchwork::wrap_plots(panels, ncol = ncol))
  dev.off()
}

save_family_figure("Conners CPT", "figure1_conners_integer_y.png", ncol = 3)
save_family_figure("Subjective-report scales", "figure2_subjective_integer_y.png", ncol = 3)

message("Clinical analysis complete. Outputs written to: ", out_dir)
