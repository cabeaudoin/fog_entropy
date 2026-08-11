



############################## Burst dynamics ################################################

library(dplyr)
library(readr)
library(tidyr)
library(ggplot2)
library(purrr)
library(pracma)

stateTable <- read_csv("~/data/4_GAIT_DATA_allpatients/combined_state_75.csv", show_col_types = FALSE)
burstTable <- read_csv("~/data/4_GAIT_DATA_allpatients/combined_burst_75.csv", show_col_types = FALSE)

state_order <- c("STAND_PRE", "INIT", "WALK", "TERM", "STAND_POST", "TURN", "FREEZE")
control_states <- c("STAND_PRE", "INIT", "WALK", "TERM", "STAND_POST", "TURN", "FREEZE")

################ supplementary table
stateTable2 <- stateTable %>%
  arrange(patient, session, start_time, end_time) %>%
  group_by(patient, session) %>%
  mutate(
    bout_id = row_number(),
    prev_state = lag(state_name),
    next_state = lead(state_name),
    tf_flag = state_name %in% c("TURN", "FREEZE"),
    tf_new_cluster = tf_flag & !lag(tf_flag, default = FALSE),
    tf_cluster = if_else(tf_flag, cumsum(tf_new_cluster), NA_integer_)
  ) %>%
  ungroup()

pre_freeze_turns <- stateTable2 %>%
  filter(state_name == "TURN", next_state == "FREEZE") %>%
  group_by(patient, session, tf_cluster) %>%
  slice_min(start_time, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(role = "pre_freeze_turn")

clean_turns <- stateTable2 %>%
  filter(
    state_name == "TURN",
    is.na(tf_cluster) | (prev_state != "FREEZE" & next_state != "FREEZE")
  ) %>%
  mutate(role = "normal_turn")

freeze_bouts <- stateTable2 %>%
  filter(state_name == "FREEZE") %>%
  semi_join(
    pre_freeze_turns %>% distinct(patient, session, tf_cluster),
    by = c("patient", "session", "tf_cluster")
  ) %>%
  mutate(role = "freeze")

turn_freeze_summary_patient <- bind_rows(
  pre_freeze_turns %>% select(patient, role, duration_sec),
  clean_turns %>% select(patient, role, duration_sec),
  freeze_bouts %>% select(patient, role, duration_sec)
) %>%
  group_by(patient, role) %>%
  summarise(
    n_bouts = n(),
    mean_sec = mean(duration_sec, na.rm = TRUE),
    sd_sec = sd(duration_sec, na.rm = TRUE),
    duration = sprintf("%.2f ± %.2f", mean_sec, sd_sec),
    .groups = "drop"
  ) %>%
  select(patient, role, n_bouts, duration) %>%
  pivot_wider(
    names_from = role,
    values_from = c(n_bouts, duration)
  ) %>%
  arrange(patient)

print(turn_freeze_summary_patient)
#write.csv(turn_freeze_summary_patient,"~/data/4_GAIT_DATA_allpatients/turn_freeze_summary_table.csv",row.names = FALSE)
################ supplementary table

shannon_entropy <- function(x, bins = 5) {
  x <- x[is.finite(x)]
  if (length(x) < 2) return(NA_real_)
  brks <- seq(min(x), max(x), length.out = bins + 1)
  if (length(unique(brks)) < 3) return(NA_real_)
  h <- hist(x, breaks = brks, plot = FALSE)
  p <- h$counts / sum(h$counts)
  p <- p[p > 0]
  -sum(p * log2(p))
}

sample_entropy <- function(x, m = 2, r = NULL) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n <= m + 1) return(NA_real_)
  if (is.null(r)) r <- 0.2 * stats::sd(x, na.rm = TRUE)
  if (!is.finite(r) || r <= 0) return(NA_real_)
  count_matches <- function(mm) {
    emb <- embed(x, mm)
    if (nrow(emb) < 2) return(NA_real_)
    d <- as.matrix(stats::dist(emb, method = "maximum"))
    diag(d) <- Inf
    sum(d <= r, na.rm = TRUE) / 2
  }
  b <- count_matches(m)
  a <- count_matches(m + 1)
  if (!is.finite(a) || !is.finite(b) || a <= 0 || b <= 0) return(NA_real_)
  -log(a / b)
}

permutation_entropy <- function(x, m = 3, delay = 1) { x <- x[is.finite(x)]; n <- length(x); if (n < (m - 1) * delay + 2) return(NA_real_); emb <- do.call(cbind, lapply(0:(m - 1), function(i) x[(1 + i * delay):(n - (m - 1 - i) * delay)])); if (nrow(emb) < 2) return(NA_real_); pats <- apply(emb, 1, function(v) paste(order(v, seq_along(v)), collapse = "-")); p <- prop.table(table(pats)); if (length(p) < 2) return(NA_real_); h <- -sum(p * log(p)); as.numeric(h / log(factorial(m))) }

lz_complexity <- function(x) { x <- x[is.finite(x)]; if (length(x) < 4) return(NA_real_); b <- as.integer(x > median(x, na.rm = TRUE)); if (length(unique(b)) < 2) return(0); s <- paste(b, collapse = ""); n <- nchar(s); c <- 1; i <- 1; k <- 1; l <- 1; while (TRUE) { if (l + k > n) { c <- c + 1; break }; if (substr(s, i + k - 1, i + k - 1) == substr(s, l + k - 1, l + k - 1)) { k <- k + 1 } else if (k > 1) { i <- i + 1; if (i == l) { c <- c + 1; l <- l + k; if (l > n) break; i <- 1; k <- 1 } else { k <- 1 } } else { i <- i + 1; if (i == l) { c <- c + 1; l <- l + 1; if (l > n) break; i <- 1 } } }; as.numeric(c / (n / log(n))) }


paired_wilcox <- function(dat, a, b, alternative = "two.sided") {
  x <- dat %>% select(all_of(c("patient", a, b))) %>% filter(complete.cases(.))
  if (nrow(x) < 1) return(NULL)
  wilcox.test(x[[a]], x[[b]], paired = TRUE, exact = FALSE, alternative = alternative)
}

stateTable2 <- stateTable %>%
  arrange(patient, session, start_time, end_time) %>%
  group_by(patient, session) %>%
  mutate(
    bout_id = row_number(),
    tf_flag = state_name %in% c("TURN", "FREEZE"),
    tf_new_cluster = tf_flag & !lag(tf_flag, default = FALSE),
    tf_cluster = if_else(tf_flag, cumsum(tf_new_cluster), NA_integer_)
  ) %>%
  ungroup()

assign_burst_to_state <- function(burst_df, state_df) {
  out <- burst_df %>%
    mutate(
      assigned_bout_id = NA_integer_,
      assigned_state_code = NA_integer_,
      assigned_state_name = NA_character_,
      assigned_state_start_time = NA_real_,
      assigned_state_end_time = NA_real_,
      assigned_state_duration_sec = NA_real_,
      assigned_tf_cluster = NA_integer_
    )
  pairs <- state_df %>% distinct(patient, session) %>% arrange(patient, session)
  for (ii in seq_len(nrow(pairs))) {
    p <- pairs$patient[ii]
    s <- pairs$session[ii]
    st <- state_df %>% filter(patient == p, session == s) %>% arrange(start_time, end_time)
    bt_idx <- which(out$patient == p & out$session == s)
    if (length(bt_idx) == 0 || nrow(st) == 0) next
    mid <- out$burst_mid_time[bt_idx]
    idx <- findInterval(mid, st$start_time)
    valid_idx <- idx >= 1 & idx <= nrow(st)
    valid <- rep(FALSE, length(idx))
    valid[valid_idx] <- mid[valid_idx] <= st$end_time[idx[valid_idx]]
    if (any(valid)) {
      out$assigned_bout_id[bt_idx[valid]] <- st$bout_id[idx[valid]]
      out$assigned_state_code[bt_idx[valid]] <- st$state_code[idx[valid]]
      out$assigned_state_name[bt_idx[valid]] <- as.character(st$state_name[idx[valid]])
      out$assigned_state_start_time[bt_idx[valid]] <- st$start_time[idx[valid]]
      out$assigned_state_end_time[bt_idx[valid]] <- st$end_time[idx[valid]]
      out$assigned_state_duration_sec[bt_idx[valid]] <- st$duration_sec[idx[valid]]
      out$assigned_tf_cluster[bt_idx[valid]] <- st$tf_cluster[idx[valid]]
    }
  }
  out
}

burst2 <- assign_burst_to_state(burstTable, stateTable2) %>%
  filter(!is.na(assigned_state_name), assigned_state_name != "UNKNOWN")

burstDynamics <- burst2 %>%
  group_by(patient, session, band, assigned_state_name) %>%
  arrange(burst_mid_time, .by_group = TRUE) %>%
  summarise(
    burst_n = n(),
    state_dur = first(assigned_state_duration_sec),
    burst_dur_total = sum(burst_duration_sec, na.rm = TRUE),
    mean_peak = mean(peak_amplitude, na.rm = TRUE),
    mean_burst_dur = mean(burst_duration_sec, na.rm = TRUE),
    ibi_vec = list(diff(burst_mid_time)),
    entropy = shannon_entropy(burst_mid_time),
    burst_rate = burst_n / state_dur,
    time_in_burst = burst_dur_total / state_dur,
    .groups = "drop"
  ) %>%
  mutate(ibi_n = lengths(ibi_vec), ibi_mean = map_dbl(ibi_vec, ~ if (length(.x) >= 1) mean(.x, na.rm = TRUE) else NA_real_),
    ibi_sd = map_dbl(ibi_vec, ~ if (length(.x) >= 2) sd(.x, na.rm = TRUE) else NA_real_),
    ibi_mad = map_dbl(ibi_vec, ~ if (length(.x) >= 2) mad(.x, constant = 1, na.rm = TRUE) else NA_real_),
    ibi_cv = map_dbl(ibi_vec, ~ if (length(.x) >= 2 && mean(.x, na.rm = TRUE) != 0) sd(.x, na.rm = TRUE) / mean(.x, na.rm = TRUE) else NA_real_),
    ibi_acf1 = map_dbl(ibi_vec, ~ if (length(.x) >= 3 && stats::sd(.x, na.rm = TRUE) > 0) cor(.x[-1], .x[-length(.x)], use = "complete.obs") else NA_real_),
    ibi_sampen = map_dbl(ibi_vec, ~ sample_entropy(.x)),
    ibi_pentropy = map_dbl(ibi_vec, ~ permutation_entropy(.x)),
    ibi_lz = map_dbl(ibi_vec, ~ lz_complexity(.x))
  ) %>%
  select(-ibi_vec)

turnFreezeDynamics <- burst2 %>%
  filter(assigned_state_name %in% c("TURN", "FREEZE")) %>%
  group_by(patient, session, band, assigned_tf_cluster, assigned_state_name) %>%
  arrange(burst_mid_time, .by_group = TRUE) %>%
  summarise(
    burst_n = n(),
    state_dur = first(assigned_state_duration_sec),
    burst_dur_total = sum(burst_duration_sec, na.rm = TRUE),
    mean_peak = mean(peak_amplitude, na.rm = TRUE),
    mean_burst_dur = mean(burst_duration_sec, na.rm = TRUE),
    ibi_vec = list(diff(burst_mid_time)),
    entropy = shannon_entropy(burst_mid_time),
    burst_rate = burst_n / state_dur,
    time_in_burst = burst_dur_total / state_dur,
    .groups = "drop"
  ) %>%
  mutate(
    ibi_n = lengths(ibi_vec),
    ibi_mean = map_dbl(ibi_vec, ~ if (length(.x) >= 1) mean(.x, na.rm = TRUE) else NA_real_),
    ibi_sd = map_dbl(ibi_vec, ~ if (length(.x) >= 2) sd(.x, na.rm = TRUE) else NA_real_),
    ibi_mad = map_dbl(ibi_vec, ~ if (length(.x) >= 2) mad(.x, constant = 1, na.rm = TRUE) else NA_real_),
    ibi_cv = map_dbl(ibi_vec, ~ if (length(.x) >= 2 && mean(.x, na.rm = TRUE) != 0) sd(.x, na.rm = TRUE) / mean(.x, na.rm = TRUE) else NA_real_),
    ibi_acf1 = map_dbl(ibi_vec, ~ if (length(.x) >= 3 && stats::sd(.x, na.rm = TRUE) > 0) cor(.x[-1], .x[-length(.x)], use = "complete.obs") else NA_real_),
    ibi_sampen = map_dbl(ibi_vec, ~ sample_entropy(.x)),
    ibi_pentropy = map_dbl(ibi_vec, ~ permutation_entropy(.x)),
    ibi_lz = map_dbl(ibi_vec, ~ lz_complexity(.x))) %>%
  select(-ibi_vec)


clusterTFWide <- turnFreezeDynamics %>%
  pivot_wider(
    id_cols = c(patient, session, band, assigned_tf_cluster),
    names_from = assigned_state_name,
    values_from = c(burst_rate, time_in_burst, mean_peak, mean_burst_dur, ibi_mean, ibi_sd, ibi_mad, ibi_cv, ibi_acf1, ibi_sampen, ibi_pentropy, ibi_lz, entropy)
  ) %>%
  filter(!is.na(burst_rate_FREEZE), !is.na(burst_rate_TURN))

patientTFWide <- turnFreezeDynamics %>%
  group_by(patient, band, assigned_state_name) %>%
  summarise(
    burst_n = sum(burst_n, na.rm = TRUE),
    state_dur = sum(state_dur, na.rm = TRUE),
    burst_dur_total = sum(burst_dur_total, na.rm = TRUE),
    burst_rate = burst_n / state_dur,
    time_in_burst = burst_dur_total / state_dur,
    mean_peak = mean(mean_peak, na.rm = TRUE),
    mean_burst_dur = mean(mean_burst_dur, na.rm = TRUE),
    ibi_mean = mean(ibi_mean, na.rm = TRUE),
    ibi_sd = mean(ibi_sd, na.rm = TRUE),
    ibi_mad = mean(ibi_mad, na.rm = TRUE),
    ibi_cv = mean(ibi_cv, na.rm = TRUE),
    ibi_acf1 = mean(ibi_acf1, na.rm = TRUE),
    ibi_sampen = mean(ibi_sampen, na.rm = TRUE),
    entropy = mean(entropy, na.rm = TRUE),
    ibi_pentropy = mean(ibi_pentropy, na.rm = TRUE),
    ibi_lz = mean(ibi_lz, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_wider(
    id_cols = c(patient, band),
    names_from = assigned_state_name,
    values_from = c(burst_rate, time_in_burst, mean_peak, mean_burst_dur, ibi_mean, ibi_sd, ibi_mad, ibi_cv, ibi_acf1, ibi_sampen, entropy, ibi_pentropy, ibi_lz)
  )

stateControls <- burstDynamics %>%
  filter(assigned_state_name %in% control_states) %>%
  mutate(assigned_state_name = factor(assigned_state_name, levels = state_order))

tfPlotData <- turnFreezeDynamics %>%
  mutate(assigned_state_name = factor(assigned_state_name, levels = c("TURN", "FREEZE")))

compare_pair <- function(dat, band_name, metric, alternative = "two.sided") {
  a <- paste0(metric, "_FREEZE")
  b <- paste0(metric, "_TURN")
  x <- dat %>%
    filter(band == band_name) %>%
    select(patient, all_of(c(a, b))) %>%
    filter(complete.cases(.))
  if (nrow(x) < 1) return(NULL)
  wilcox.test(x[[a]], x[[b]], paired = TRUE, exact = FALSE, alternative = alternative)
}


compare_pair(clusterTFWide, "high", "burst_rate",      alternative = "greater")
compare_pair(clusterTFWide, "high", "time_in_burst",   alternative = "greater")
compare_pair(clusterTFWide, "high", "ibi_cv",          alternative = "less")
compare_pair(clusterTFWide, "high", "ibi_mad",         alternative = "less")
compare_pair(clusterTFWide, "high", "ibi_acf1",        alternative = "greater")
compare_pair(clusterTFWide, "high", "ibi_sampen",      alternative = "less")
compare_pair(clusterTFWide, "high", "entropy",         alternative = "less")
compare_pair(clusterTFWide, "high", "ibi_pentropy",         alternative = "less")
compare_pair(clusterTFWide, "high", "ibi_lz",         alternative = "greater")

compare_pair(clusterTFWide, "low", "burst_rate",       alternative = "greater")
compare_pair(clusterTFWide, "low", "time_in_burst",    alternative = "greater")
compare_pair(clusterTFWide, "low", "ibi_cv",           alternative = "less")
compare_pair(clusterTFWide, "low", "ibi_mad",          alternative = "less")
compare_pair(clusterTFWide, "low", "ibi_acf1",         alternative = "greater")
compare_pair(clusterTFWide, "low", "ibi_sampen",       alternative = "less")
compare_pair(clusterTFWide, "low", "entropy",          alternative = "less")
compare_pair(clusterTFWide, "low", "ibi_pentropy",          alternative = "less")
compare_pair(clusterTFWide, "low", "ibi_lz",          alternative = "greater")

compare_pair(patientTFWide, "high", "burst_rate",      alternative = "greater")
compare_pair(patientTFWide, "high", "time_in_burst",   alternative = "greater")
compare_pair(patientTFWide, "high", "ibi_cv",          alternative = "less")
compare_pair(patientTFWide, "high", "ibi_mad",         alternative = "less")
compare_pair(patientTFWide, "high", "ibi_acf1",        alternative = "greater")
compare_pair(patientTFWide, "high", "ibi_sampen",      alternative = "less")
compare_pair(patientTFWide, "high", "entropy",         alternative = "less")
compare_pair(patientTFWide, "high", "ibi_pentropy",         alternative = "less")
compare_pair(patientTFWide, "high", "ibi_lz",         alternative = "greater")

compare_pair(patientTFWide, "low", "burst_rate",       alternative = "greater")
compare_pair(patientTFWide, "low", "time_in_burst",    alternative = "greater")
compare_pair(patientTFWide, "low", "ibi_cv",           alternative = "less")
compare_pair(patientTFWide, "low", "ibi_mad",          alternative = "less")
compare_pair(patientTFWide, "low", "ibi_acf1",         alternative = "greater")
compare_pair(patientTFWide, "low", "ibi_sampen",       alternative = "less")
compare_pair(patientTFWide, "low", "entropy",          alternative = "less")
compare_pair(patientTFWide, "low", "ibi_pentropy",          alternative = "less")
compare_pair(patientTFWide, "low", "ibi_lz",          alternative = "greater")



ggplot(stateControls, aes(x = assigned_state_name, y = burst_rate, fill = assigned_state_name, shape=patient)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.25) +
  geom_jitter(width = 0.08, alpha = 0.55, size = 1.5) +
  facet_wrap(~band) +
  theme_classic() +
  labs(x = NULL, y = "Burst rate per second", title = "Burst rate by state")

ggplot(stateControls, aes(x = assigned_state_name, y = time_in_burst, fill = assigned_state_name, shape=patient)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.25) +
  geom_jitter(width = 0.08, alpha = 0.55, size = 1.5) +
  facet_wrap(~band) +
  theme_classic() +
  labs(x = NULL, y = "Time in burst (fraction of state)", title = "Time-in-burst by state")

ggplot(stateControls, aes(x = assigned_state_name, y = ibi_cv, fill = assigned_state_name)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.25) +
  geom_jitter(width = 0.08, alpha = 0.55, size = 1.5) +
  facet_wrap(~band) +
  theme_classic() +
  labs(x = NULL, y = "IBI coefficient of variation", title = "Burst timing variability by state")

ggplot(stateControls, aes(x = assigned_state_name, y = entropy, fill = assigned_state_name, shape=patient)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.25) +
  geom_jitter(width = 0.08, alpha = 0.55, size = 1.5) +
  facet_wrap(~band) +
  theme_classic() +
  labs(x = NULL, y = "Burst timing entropy", title = "Burst timing entropy by state")




### Figures
fig2_long <- clusterTFWide %>%
  mutate(
    band = factor(band, levels = c("low", "high")),
    cluster_id = interaction(patient, session, assigned_tf_cluster, drop = TRUE)
  ) %>%
  pivot_longer(
    cols = matches("^(ibi_cv|ibi_mad|entropy|ibi_lz)_(TURN|FREEZE)$"),
    names_to = c("metric", "state"),
    names_pattern = "^(ibi_cv|ibi_mad|entropy|ibi_lz)_(TURN|FREEZE)$",
    values_to = "value"
  ) %>%
  mutate(
    state = recode(state, TURN = "Turn", FREEZE = "Freeze"),
    metric = recode(metric,
                    ibi_cv = "IBI CV",
                    ibi_mad = "IBI MAD",
                    entropy = "Entropy",
                    ibi_lz = "Lempel–Ziv")
  )

plot_fig2_metric <- function(metric_name, ylab, panel_title) {
  fig2_long %>%
    filter(metric == metric_name) %>%
    ggplot(aes(x = state, y = value)) +
    geom_line(aes(group = cluster_id), alpha = 0.35, linewidth = 0.5, color = "grey40") +
    geom_point(size = 2.2) +
    stat_summary(fun = mean, geom = "point", size = 3.0, color = "#E69F00") +
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.08, color = "#E69F00", linewidth = 0.8) +
    facet_wrap(~band, labeller = labeller(band = c(low = "Low β", high = "High β"))) +
    scale_x_discrete(labels = c(Turn = "Turn", Freeze = "Freeze")) +
    theme_classic() +
    theme(legend.position = "none", plot.title = element_text(face = "bold"), strip.text.x = element_text(size = 20)) +
    labs(x = NULL, y = ylab, title = "") + theme(axis.text.x = element_text(size = 20, face = "bold"), axis.text.y = element_text(size = 20), axis.title.y = element_text(size = 20), legend.title = element_text(size = 20, face = "bold"), legend.text = element_text(size = 20), plot.title = element_text(size = 20))
}

p2A <- plot_fig2_metric("IBI CV", "IBI coefficient of variation", "A"); p2A
p2B <- plot_fig2_metric("IBI MAD", "Median absolute deviation", "B"); p2B
p2C <- plot_fig2_metric("Lempel–Ziv", "Lempel-Ziv complexity", "C"); p2C



fig2_stats <- turnFreezeDynamics %>%
  filter(assigned_state_name %in% c("TURN", "FREEZE")) %>%
  group_by(patient, band, assigned_state_name) %>%
  summarise(
    ibi_cv = mean(ibi_cv, na.rm = TRUE),
    ibi_mad = mean(ibi_mad, na.rm = TRUE),
    entropy = mean(entropy, na.rm = TRUE),
    ibi_lz = mean(ibi_lz, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    assigned_state_name = factor(assigned_state_name, levels = c("TURN", "FREEZE")),
    band = factor(band, levels = c("low", "high"))
  )

p2A <- ggplot(fig2_stats, aes(x = assigned_state_name, y = ibi_cv)) +
  geom_line(aes(group = patient), alpha = 0.4, linewidth = 0.5, color = "grey40") +
  geom_point(size = 2.5) +
  stat_summary(fun = mean, geom = "point", size = 3.2, color = "#E69F00") +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.08, color = "#E69F00", linewidth = 0.8) +
  facet_wrap(~band, labeller = labeller(band = c(low = "Low β", high = "High β"))) +
  scale_x_discrete(labels = c(TURN = "Turn", FREEZE = "Freeze")) +
  theme_classic() +
  theme(legend.position = "none", plot.title = element_text(face = "bold")) +
  labs(x = NULL, y = "IBI coefficient of variation", title = "A")
p2A

p2B <- ggplot(fig2_stats, aes(x = assigned_state_name, y = ibi_mad)) +
  geom_line(aes(group = patient), alpha = 0.4, linewidth = 0.5, color = "grey40") +
  geom_point(size = 2.5) +
  stat_summary(fun = mean, geom = "point", size = 3.2, color = "#E69F00") +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.08, color = "#E69F00", linewidth = 0.8) +
  facet_wrap(~band, labeller = labeller(band = c(low = "Low β", high = "High β"))) +
  scale_x_discrete(labels = c(TURN = "Turn", FREEZE = "Freeze")) +
  theme_classic() +
  theme(legend.position = "none", plot.title = element_text(face = "bold")) +
  labs(x = NULL, y = "Median absolute deviation", title = "B")
p2B


burst_state_delta <- patientTFWide %>%
  mutate(
    delta_cv = ibi_cv_FREEZE - ibi_cv_TURN,
    delta_mad = ibi_mad_FREEZE - ibi_mad_TURN,
    delta_entropy = entropy_FREEZE - entropy_TURN,
    delta_lz = ibi_lz_FREEZE - ibi_lz_TURN
  ) %>%
  select(patient, band, delta_cv, delta_mad, delta_entropy, delta_lz)

updrs_df <- tibble::tribble(~patient, ~updrs, "PD06", 30, "PD09", 37, "PD13", 45, "PD19", 17)
burst_state_delta <- burst_state_delta %>% left_join(updrs_df, by = "patient")

burst_state_delta %>% group_by(band) %>% summarise(test = list(cor.test(updrs, delta_cv, method = "spearman", exact = FALSE)), .groups = "drop") %>%  mutate(rho = purrr::map_dbl(test, ~ unname(.x$estimate)), p = purrr::map_dbl(test, ~ .x$p.value) ) %>% select(band, rho, p)

ggplot(burst_state_delta, aes(x = updrs, y = delta_cv, label = patient)) +
  geom_point(size = 3) +
  geom_text(nudge_y = 0.02, size = 3) +
  facet_wrap(~band) +
  theme_classic() +
  labs(x = "UPDRS", y = "Freeze - Pre-freeze CV")

burst_state_delta %>% group_by(band) %>% summarise(test = list(cor.test(updrs, delta_mad, method = "spearman", exact = FALSE)), .groups = "drop") %>% mutate(rho = purrr::map_dbl(test, ~ unname(.x$estimate)), p = purrr::map_dbl(test, ~ .x$p.value)) %>% select(band, rho, p)

ggplot(burst_state_delta, aes(x = updrs, y = delta_mad, label = patient)) +
  geom_point(size = 3) +
  geom_text(nudge_y = 0.02, size = 3) +
  facet_wrap(~band) +
  theme_classic() +
  labs(x = "UPDRS", y = "Freeze - Pre-freeze MAD")

###################################################################################################




############################## Pre-freeze turn vs. non-freeze turn clusters #############################################

library(dplyr)
library(readr)
library(tidyr)
library(purrr)

stateTable <- read_csv("~/data/4_GAIT_DATA_allpatients/combined_state_75.csv",
                       show_col_types = FALSE)
burstTable <- read_csv("~/data/4_GAIT_DATA_allpatients/combined_burst_75.csv",
                       show_col_types = FALSE)

shannon_entropy <- function(x, bins = 5) {
  x <- x[is.finite(x)]
  if (length(x) < 2) return(NA_real_)
  brks <- seq(min(x), max(x), length.out = bins + 1)
  if (length(unique(brks)) < 3) return(NA_real_)
  h <- hist(x, breaks = brks, plot = FALSE)
  p <- h$counts / sum(h$counts)
  p <- p[p > 0]
  -sum(p * log2(p))
}

sample_entropy <- function(x, m = 2, r = NULL) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n <= m + 1) return(NA_real_)
  if (is.null(r)) r <- 0.2 * stats::sd(x, na.rm = TRUE)
  if (!is.finite(r) || r <= 0) return(NA_real_)
  count_matches <- function(mm) {
    emb <- embed(x, mm)
    if (nrow(emb) < 2) return(NA_real_)
    d <- as.matrix(stats::dist(emb, method = "maximum"))
    diag(d) <- Inf
    sum(d <= r, na.rm = TRUE) / 2
  }
  b <- count_matches(m)
  a <- count_matches(m + 1)
  if (!is.finite(a) || !is.finite(b) || a <= 0 || b <= 0) return(NA_real_)
  -log(a / b)
}

permutation_entropy <- function(x, m = 3, delay = 1) { x <- x[is.finite(x)]; n <- length(x); if (n < (m - 1) * delay + 2) return(NA_real_); emb <- do.call(cbind, lapply(0:(m - 1), function(i) x[(1 + i * delay):(n - (m - 1 - i) * delay)])); if (nrow(emb) < 2) return(NA_real_); pats <- apply(emb, 1, function(v) paste(order(v, seq_along(v)), collapse = "-")); p <- prop.table(table(pats)); if (length(p) < 2) return(NA_real_); h <- -sum(p * log(p)); as.numeric(h / log(factorial(m))) }

lz_complexity <- function(x) { x <- x[is.finite(x)]; if (length(x) < 4) return(NA_real_); b <- as.integer(x > median(x, na.rm = TRUE)); if (length(unique(b)) < 2) return(0); s <- paste(b, collapse = ""); n <- nchar(s); c <- 1; i <- 1; k <- 1; l <- 1; while (TRUE) { if (l + k > n) { c <- c + 1; break }; if (substr(s, i + k - 1, i + k - 1) == substr(s, l + k - 1, l + k - 1)) { k <- k + 1 } else if (k > 1) { i <- i + 1; if (i == l) { c <- c + 1; l <- l + k; if (l > n) break; i <- 1; k <- 1 } else { k <- 1 } } else { i <- i + 1; if (i == l) { c <- c + 1; l <- l + 1; if (l > n) break; i <- 1 } } }; as.numeric(c / (n / log(n))) }


stateTable2 <- stateTable %>%
  arrange(patient, session, start_time, end_time) %>%
  group_by(patient, session) %>%
  mutate(
    bout_id = row_number(),
    prev_state = lag(state_name),
    next_state = lead(state_name),
    tf_flag = state_name %in% c("TURN", "FREEZE"),
    tf_new_cluster = tf_flag & !lag(tf_flag, default = FALSE),
    tf_cluster = if_else(tf_flag, cumsum(tf_new_cluster), NA_integer_)
  ) %>%
  ungroup()

assign_burst_to_state <- function(burst_df, state_df) {
  out <- burst_df %>%
    mutate(
      assigned_bout_id = NA_integer_,
      assigned_state_code = NA_integer_,
      assigned_state_name = NA_character_,
      assigned_state_start_time = NA_real_,
      assigned_state_end_time = NA_real_,
      assigned_state_duration_sec = NA_real_,
      assigned_tf_cluster = NA_integer_,
      prev_state = NA_character_,
      next_state = NA_character_
    )
  
  pairs <- state_df %>% distinct(patient, session) %>% arrange(patient, session)
  
  for (ii in seq_len(nrow(pairs))) {
    p <- pairs$patient[ii]
    s <- pairs$session[ii]
    st <- state_df %>% filter(patient == p, session == s) %>% arrange(start_time, end_time)
    bt_idx <- which(out$patient == p & out$session == s)
    if (length(bt_idx) == 0 || nrow(st) == 0) next
    
    mid <- out$burst_mid_time[bt_idx]
    idx <- findInterval(mid, st$start_time)
    valid_idx <- idx >= 1 & idx <= nrow(st)
    valid <- rep(FALSE, length(idx))
    valid[valid_idx] <- mid[valid_idx] <= st$end_time[idx[valid_idx]]
    
    if (any(valid)) {
      out$assigned_bout_id[bt_idx[valid]] <- st$bout_id[idx[valid]]
      out$assigned_state_code[bt_idx[valid]] <- st$state_code[idx[valid]]
      out$assigned_state_name[bt_idx[valid]] <- as.character(st$state_name[idx[valid]])
      out$assigned_state_start_time[bt_idx[valid]] <- st$start_time[idx[valid]]
      out$assigned_state_end_time[bt_idx[valid]] <- st$end_time[idx[valid]]
      out$assigned_state_duration_sec[bt_idx[valid]] <- st$duration_sec[idx[valid]]
      out$assigned_tf_cluster[bt_idx[valid]] <- st$tf_cluster[idx[valid]]
      out$prev_state[bt_idx[valid]] <- as.character(st$prev_state[idx[valid]])
      out$next_state[bt_idx[valid]] <- as.character(st$next_state[idx[valid]])
    }
  }
  out
}

burst2 <- assign_burst_to_state(burstTable, stateTable2) %>%
  filter(!is.na(assigned_state_name), assigned_state_name != "UNKNOWN")

# One representative pre-freeze TURN per tf_cluster
pre_freeze_turns <- stateTable2 %>%
  filter(state_name == "TURN", next_state == "FREEZE") %>%
  group_by(patient, session, tf_cluster) %>%
  slice_min(start_time, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(turn_role = "pre_freeze_turn")

# Truly clean TURNs: not adjacent to FREEZE on either side
clean_turns <- stateTable2 %>%
  filter(
    state_name == "TURN",
    is.na(tf_cluster) | (prev_state != "FREEZE" & next_state != "FREEZE")
  ) %>%
  mutate(turn_role = "clean_turn")

turn_states <- bind_rows(pre_freeze_turns, clean_turns) %>%
  select(patient, session, bout_id, turn_role)

turnBurst2 <- burst2 %>%
  inner_join(turn_states, by = c("patient", "session", "assigned_bout_id" = "bout_id"))

turnDynamics <- turnBurst2 %>%
  group_by(patient, session, band, turn_role) %>%
  arrange(burst_mid_time, .by_group = TRUE) %>%
  summarise(
    burst_n = n(),
    state_dur = first(assigned_state_duration_sec),
    burst_dur_total = sum(burst_duration_sec, na.rm = TRUE),
    mean_peak = mean(peak_amplitude, na.rm = TRUE),
    mean_burst_dur = mean(burst_duration_sec, na.rm = TRUE),
    ibi_vec = list(diff(burst_mid_time)),
    entropy = shannon_entropy(burst_mid_time),
    burst_rate = burst_n / state_dur,
    time_in_burst = burst_dur_total / state_dur,
    .groups = "drop"
  ) %>%
  mutate(
    ibi_n = lengths(ibi_vec),
    ibi_mean = map_dbl(ibi_vec, ~ if (length(.x) >= 1) mean(.x, na.rm = TRUE) else NA_real_),
    ibi_sd = map_dbl(ibi_vec, ~ if (length(.x) >= 2) sd(.x, na.rm = TRUE) else NA_real_),
    ibi_mad = map_dbl(ibi_vec, ~ if (length(.x) >= 2) mad(.x, constant = 1, na.rm = TRUE) else NA_real_),
    ibi_cv = map_dbl(ibi_vec, ~ if (length(.x) >= 2 && mean(.x, na.rm = TRUE) != 0) sd(.x, na.rm = TRUE) / mean(.x, na.rm = TRUE) else NA_real_),
    ibi_acf1 = map_dbl(ibi_vec, ~ if (length(.x) >= 3 && stats::sd(.x, na.rm = TRUE) > 0) cor(.x[-1], .x[-length(.x)], use = "complete.obs") else NA_real_),
    ibi_sampen = map_dbl(ibi_vec, ~ sample_entropy(.x)),
    ibi_pentropy = map_dbl(ibi_vec, ~ permutation_entropy(.x)),
    ibi_lz = map_dbl(ibi_vec, ~ lz_complexity(.x))
  ) %>%
  select(-ibi_vec)

library(lme4)
# fit <- lmer(entropy ~ turn_role * band + (1 | patient/session), data = turnDynamics)
fit <- lmer(entropy ~ turn_role * band + (1 | patient), data = turnDynamics)
summary(fit)

fit <- lmer(ibi_sampen ~ turn_role * band + (1 | patient), data = turnDynamics)
fit <- lmer(ibi_pentropy ~ turn_role * band + (1 | patient), data = turnDynamics)
fit <- lmer(ibi_lz ~ turn_role * band + (1 | patient), data = turnDynamics)
summary(fit)



library(lmerTest)
fit <- lmer(entropy ~ turn_role * band + (1 | patient), data = turnDynamics)
fit <- lmer(ibi_lz ~ turn_role * band + (1 | patient), data = turnDynamics)
summary(fit)

fit_high <- lmer(entropy ~ turn_role + (1 | patient), data = turnDynamics %>% filter(band == "high"))
fit_high <- lmer(ibi_sampen ~ turn_role + (1 | patient), data = turnDynamics %>% filter(band == "high"))
fit_high <- lmer(ibi_pentropy ~ turn_role + (1 | patient), data = turnDynamics %>% filter(band == "high"))
fit_high <- lmer(ibi_lz ~ turn_role + (1 | patient), data = turnDynamics %>% filter(band == "high"))
fit_high <- lmer(ibi_cv ~ turn_role + (1 | patient), data = turnDynamics %>% filter(band == "high"))
fit_high <- lmer(ibi_mad ~ turn_role + (1 | patient), data = turnDynamics %>% filter(band == "high"))
fit_high <- lmer(ibi_acf1 ~ turn_role + (1 | patient), data = turnDynamics %>% filter(band == "high"))
summary(fit_high)


fit_low <- lmer(entropy ~ turn_role + (1 | patient), data = turnDynamics %>% filter(band == "low"))
fit_low <- lmer(ibi_sampen ~ turn_role + (1 | patient), data = turnDynamics %>% filter(band == "low"))
fit_low <- lmer(ibi_pentropy ~ turn_role + (1 | patient), data = turnDynamics %>% filter(band == "low"))
fit_low <- lmer(ibi_lz ~ turn_role + (1 | patient), data = turnDynamics %>% filter(band == "low"))
fit_low <- lmer(ibi_cv ~ turn_role + (1 | patient), data = turnDynamics %>% filter(band == "low"))
fit_low <- lmer(ibi_mad ~ turn_role + (1 | patient), data = turnDynamics %>% filter(band == "low"))
fit_low <- lmer(ibi_acf1 ~ turn_role + (1 | patient), data = turnDynamics %>% filter(band == "low"))
summary(fit_low)



entropy_patient <- turnDynamics %>%
  filter(turn_role %in% c("pre_freeze_turn","clean_turn")) %>%
  group_by(patient, turn_role) %>%
  summarise(ibi_lz = mean(ibi_lz, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = turn_role, values_from = ibi_lz)
entropy_patient <- entropy_patient %>%
  mutate(diff = pre_freeze_turn - clean_turn)
mean_diff <- mean(entropy_patient$diff, na.rm = TRUE)
sem_diff  <- sd(entropy_patient$diff, na.rm = TRUE) / sqrt(nrow(entropy_patient))
sprintf("Δ = %.3f ± %.3f (SEM)", mean_diff, sem_diff)



### Figures

fig1_stats <- turnDynamics %>%
  filter(turn_role %in% c("pre_freeze_turn", "clean_turn")) %>%
  group_by(patient, band, turn_role) %>%
  summarise(
    entropy = mean(entropy, na.rm = TRUE),
    ibi_lz = mean(ibi_lz, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    turn_role = factor(turn_role, levels = c("clean_turn", "pre_freeze_turn")),
    band = factor(band, levels = c("low", "high"))
  )

pA <- ggplot(fig1_stats, aes(x = turn_role, y = entropy)) +
  geom_line(aes(group = patient), alpha = 0.4, linewidth = 0.5, color = "grey40") +
  geom_point(size = 2.5) +
  stat_summary(fun = mean, geom = "point", size = 3.2, color = "#E69F00") +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.08, color = "#E69F00", linewidth = 0.8) +
  facet_wrap(~band, labeller = labeller(band = c(low = "Low β", high = "High β"))) +
  scale_x_discrete(labels = c(clean_turn = "Stable", pre_freeze_turn = "Pre-freeze")) +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.title.y = element_text(size = 12),
    strip.text = element_text(size = 11),
    plot.title = element_text(face = "bold"),
    strip.text.x = element_text(size = 20)
  ) +
  labs(x = "", y = "Shannon entropy") + theme(axis.text.x = element_text(size = 20, face = "bold"), axis.text.y = element_text(size = 20), axis.title.y = element_text(size = 20), legend.title = element_text(size = 20, face = "bold"), legend.text = element_text(size = 20), plot.title = element_text(size = 20))
pA

pB <- ggplot(fig1_stats, aes(x = turn_role, y = ibi_lz)) +
  geom_line(aes(group = patient), alpha = 0.4, linewidth = 0.5, color = "grey40") +
  geom_point(size = 2.5) +
  stat_summary(fun = mean, geom = "point", size = 3.2, color = "#E69F00") +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.08, color = "#E69F00", linewidth = 0.8) +
  facet_wrap(~band, labeller = labeller(band = c(low = "Low β", high = "High β"))) +
  scale_x_discrete(labels = c(clean_turn = "Stable", pre_freeze_turn = "Pre-freeze")) +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.title.y = element_text(size = 12),
    strip.text = element_text(size = 11),
    plot.title = element_text(face = "bold"),
    strip.text.x = element_text(size = 20)
  ) +
labs(x = "", y = "Lempel-Ziv complexity") + theme(axis.text.x = element_text(size = 20, face = "bold"), axis.text.y = element_text(size = 20), axis.title.y = element_text(size = 20), legend.title = element_text(size = 20, face = "bold"), legend.text = element_text(size = 20), plot.title = element_text(size = 20))
pB




entropy_delta <- fig1_stats %>%
  select(patient, band, turn_role, ibi_lz) %>%
  pivot_wider(names_from = turn_role, values_from = ibi_lz) %>%
  mutate(delta_entropy = clean_turn - pre_freeze_turn)

updrs_df <- tibble::tribble(~patient, ~updrs, "PD06", 30, "PD09", 37, "PD19", 17, "PD13", 45)
entropy_delta_df <- entropy_delta %>% left_join(updrs_df, by = "patient")

ggplot(entropy_delta_df, aes(x = updrs, y = delta_entropy, label = patient)) +
  geom_point(size = 3) +
  geom_text(nudge_y = 0.02) +
  theme_classic() +
  labs(x = "UPDRS (motor score)", y = "Δ Entropy (Stable - Pre-freeze)")
ggplot(entropy_delta_df, aes(x = updrs, y = delta_entropy, label = patient)) +
  geom_point(size = 3) +
  geom_text(nudge_y = 0.02) +
  facet_wrap(~band) +
  theme_classic() +
  labs(x = "UPDRS", y = "Δ Entropy (Stable − Pre-freeze)") + geom_smooth(method = "lm", se = FALSE, linetype = "dashed")

cor.test(entropy_delta_df$updrs, entropy_delta_df$delta_entropy,
         method = "spearman", exact = FALSE)

entropy_delta_df %>%
  group_by(band) %>%
  summarise(
    test = list(cor.test(updrs, delta_entropy, method = "spearman", exact = FALSE))
  ) %>%
  mutate(
    rho = map_dbl(test, ~ .x$estimate),
    p = map_dbl(test, ~ .x$p.value)
  ) %>%
  select(band, rho, p)



###################################################################################################


############################## PAC #############################################

library(dplyr)
library(tidyr)
library(purrr)
library(readr)

pac_files <- tibble::tribble(
  ~pac_file, ~path,
  "theta_high", "~/data/4_GAIT_DATA_allpatients/combined_pac_theta-high_75.csv",
  "theta_low",  "~/data/4_GAIT_DATA_allpatients/combined_pac_theta-low_75.csv",
  "alpha_low",  "~/data/4_GAIT_DATA_allpatients/combined_pac_alpha-low_75.csv",
  "alpha_high", "~/data/4_GAIT_DATA_allpatients/combined_pac_alpha-high_75.csv"
)

pac_all <- map_dfr(seq_len(nrow(pac_files)), function(i) {
  read_csv(pac_files$path[i], show_col_types = FALSE) %>%
    mutate(pac_file = pac_files$pac_file[i])
})

# ---- core stats function ----
run_pac_test <- function(dat, ep1, ep2) {
  x <- dat %>%
    filter(episodeType %in% c(ep1, ep2)) %>%
    group_by(patient, session, episodeType) %>%
    summarise(mi = mean(mi, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = episodeType, values_from = mi) %>%
    filter(complete.cases(.))
  
  if (nrow(x) < 2) {
    return(tibble(
      n = nrow(x),
      mean_diff = NA_real_,
      median_diff = NA_real_,
      p_value = NA_real_
    ))
  }
  
  wt <- wilcox.test(x[[ep1]], x[[ep2]], paired = TRUE, exact = FALSE)
  
  tibble(
    n = nrow(x),
    mean_diff = mean(x[[ep1]] - x[[ep2]], na.rm = TRUE),
    median_diff = median(x[[ep1]] - x[[ep2]], na.rm = TRUE),
    p_value = wt$p.value
  )
}

# ---- 1) PRE-FREEZE vs STABLE ----
pac_pred <- map_dfr(split(pac_all, pac_all$pac_file), function(dat) {
  res <- run_pac_test(dat, "preFreezeTurn", "stableTurn")
  res$pac_file <- unique(dat$pac_file)
  res$contrast <- "preFreezeTurn vs stableTurn"
  res
}) %>%
  mutate(q_value = p.adjust(p_value, method = "BH")) %>%
  select(pac_file, contrast, everything())

# ---- 2) FREEZE vs PRE-FREEZE ----
pac_state <- map_dfr(split(pac_all, pac_all$pac_file), function(dat) {
  res <- run_pac_test(dat, "freeze", "preFreezeTurn")
  res$pac_file <- unique(dat$pac_file)
  res$contrast <- "freeze vs preFreezeTurn"
  res
}) %>%
  mutate(q_value = p.adjust(p_value, method = "BH")) %>%
  select(pac_file, contrast, everything())

pac_state2 <- map_dfr(split(pac_all, pac_all$pac_file), function(dat) {
  res <- run_pac_test(dat, "freeze", "stableTurn")
  res$pac_file <- unique(dat$pac_file)
  res$contrast <- "freeze vs stableTurn"
  res
})

# combine if you want
pac_results <- bind_rows(pac_pred, pac_state, pac_state2) %>%
  mutate(q_value = p.adjust(p_value, method = "BH")) %>%
  arrange(contrast, pac_file)

pac_results




### Figures
fig2_pac <- pac_all %>%
  filter(episodeType %in% c("preFreezeTurn", "freeze")) %>%
  group_by(patient, session, episodeType, pac_file) %>%
  summarise(mi = mean(mi, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    state = recode(episodeType, preFreezeTurn = "Turn", freeze = "Freeze"),
    band = factor(pac_file,
                  levels = c("theta_low", "theta_high", "alpha_low", "alpha_high"),
                  labels = c("θ–low β", "θ–high β", "α–low β", "α–high β"))
  )


paired_pac_summary <- function(dat, ep1, ep2, contrast_label) {
  dat %>%
    filter(episodeType %in% c(ep1, ep2)) %>%
    group_by(patient, session, pac_file, episodeType) %>%
    summarise(mi = mean(mi, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = episodeType, values_from = mi) %>%
    filter(complete.cases(.)) %>%
    mutate(diff = .data[[ep1]] - .data[[ep2]]) %>%
    group_by(pac_file) %>%
    summarise(
      n = n(),
      mean_diff = mean(diff, na.rm = TRUE),
      se = sd(diff, na.rm = TRUE) / sqrt(n()),
      ci_low = mean_diff - 1.96 * se,
      ci_high = mean_diff + 1.96 * se,
      p_value = wilcox.test(.data[[ep1]], .data[[ep2]], paired = TRUE, exact = FALSE)$p.value,
      .groups = "drop"
    ) %>%
    mutate(contrast = contrast_label)
}

pac_sum <- bind_rows(
  paired_pac_summary(pac_all, "freeze", "preFreezeTurn", "Freeze - Pre-freeze"),
  paired_pac_summary(pac_all, "freeze", "stableTurn", "Freeze - Stable")
) %>%
  mutate(
    band = recode(pac_file,
                  theta_low  = "θ-low β",
                  theta_high = "θ-high β",
                  alpha_low  = "α-low β",
                  alpha_high = "α-high β"
    ),
    band = factor(band, levels = c("θ-low β", "θ-high β", "α-low β", "α-high β")),
    contrast = factor(contrast, levels = c("Freeze - Pre-freeze", "Freeze - Stable"))
  )

p2D_forest <- ggplot(pac_sum, aes(x = mean_diff, y = band)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_pointrange(aes(xmin = ci_low, xmax = ci_high), linewidth = 0.6) +
  theme_classic() +
  theme(panel.spacing = unit(4, "lines"), ) +
  labs(x = expression(Delta*"MI (paired mean difference)"), y = NULL, title = "") + theme(axis.text.x = element_text(size = 16), axis.text.y = element_text(size = 20), axis.title.y = element_text(size = 20), legend.title = element_text(size = 20, face = "bold"), legend.text = element_text(size = 20), plot.title = element_text(size = 20), axis.title.x = element_text(size = 20)) + 
  facet_wrap(~contrast, scales = "free_x", nrow = 1) +
  scale_x_continuous(expand = expansion(mult = c(0.15, 0.22))) +
  theme(panel.spacing = unit(1.5, "lines"), plot.margin = margin(8, 25, 8, 8), strip.text.x = element_text(size = 20))
p2D_forest


# clinical figure
updrs_df <- tibble::tribble(
  ~patient, ~updrs,
  "PD06", 30,
  "PD09", 37,
  "PD13", 45,
  "PD19", 17
)

pac_delta <- pac_all %>%
  filter(episodeType %in% c("preFreezeTurn", "freeze")) %>%
  group_by(patient, session, pac_file, episodeType) %>%
  summarise(mi = mean(mi, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = episodeType, values_from = mi) %>%
  filter(complete.cases(.)) %>%
  group_by(patient, pac_file) %>%
  summarise(
    preFreezeTurn = mean(preFreezeTurn, na.rm = TRUE),
    freeze = mean(freeze, na.rm = TRUE),
    delta_pac = freeze - preFreezeTurn,
    .groups = "drop"
  ) %>%
  mutate(
    band = recode(pac_file,
                  theta_low  = "theta-low",
                  theta_high = "theta-high",
                  alpha_low  = "alpha-low",
                  alpha_high = "alpha-high"
    )
  ) %>%
  left_join(updrs_df, by = "patient")

pac_delta %>%
  group_by(band) %>%
  summarise(
    test = list(cor.test(updrs, delta_pac, method = "spearman", exact = FALSE)),
    .groups = "drop"
  ) %>%
  mutate(
    rho = map_dbl(test, ~ unname(.x$estimate)),
    p = map_dbl(test, ~ .x$p.value)
  ) %>%
  select(band, rho, p)

ggplot(pac_delta, aes(x = updrs, y = delta_pac, label = patient)) +
  geom_point(size = 3) +
  geom_text(nudge_y = 0.0001, size = 3) +
  facet_wrap(~band, scales = "free_y") +
  theme_classic() +
  labs(x = "UPDRS", y = "Freeze - Pre-freeze PAC")

pac_delta %>% group_by(band) %>% summarise(test = list(cor.test(updrs, delta_pac, method = "spearman", exact = FALSE)), .groups = "drop") %>% mutate(rho = map_dbl(test, ~ unname(.x$estimate)), p = map_dbl(test, ~ .x$p.value)) %>% select(band, rho, p)

pac_delta %>% rename(delta = delta_pac) %>% group_by(band) %>% summarise(test = list(cor.test(updrs, delta, method = "spearman", exact = FALSE)),  .groups = "drop") %>% mutate(rho = map_dbl(test, ~ unname(.x$estimate)), p = map_dbl(test, ~ .x$p.value)) %>% select(band, rho, p)




########################################### Decoder #############################################

library(dplyr)
library(tidyr)
library(purrr)
library(pROC)

stateTable <- read_csv("~/data/4_GAIT_DATA_allpatients/combined_state_75.csv",
                       show_col_types = FALSE)
burstTable <- read_csv("~/data/4_GAIT_DATA_allpatients/combined_burst_75.csv",
                       show_col_types = FALSE)

shannon_entropy <- function(x, bins = 5) {
  x <- x[is.finite(x)]
  if (length(x) < 2) return(NA_real_)
  brks <- seq(min(x), max(x), length.out = bins + 1)
  if (length(unique(brks)) < 3) return(NA_real_)
  h <- hist(x, breaks = brks, plot = FALSE)
  p <- h$counts / sum(h$counts)
  p <- p[p > 0]
  -sum(p * log2(p))
}

sample_entropy <- function(x, m = 2, r = NULL) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n <= m + 1) return(NA_real_)
  if (is.null(r)) r <- 0.2 * stats::sd(x, na.rm = TRUE)
  if (!is.finite(r) || r <= 0) return(NA_real_)
  count_matches <- function(mm) {
    emb <- embed(x, mm)
    if (nrow(emb) < 2) return(NA_real_)
    d <- as.matrix(stats::dist(emb, method = "maximum"))
    diag(d) <- Inf
    sum(d <= r, na.rm = TRUE) / 2
  }
  b <- count_matches(m)
  a <- count_matches(m + 1)
  if (!is.finite(a) || !is.finite(b) || a <= 0 || b <= 0) return(NA_real_)
  -log(a / b)
}

permutation_entropy <- function(x, m = 3, delay = 1) { x <- x[is.finite(x)]; n <- length(x); if (n < (m - 1) * delay + 2) return(NA_real_); emb <- do.call(cbind, lapply(0:(m - 1), function(i) x[(1 + i * delay):(n - (m - 1 - i) * delay)])); if (nrow(emb) < 2) return(NA_real_); pats <- apply(emb, 1, function(v) paste(order(v, seq_along(v)), collapse = "-")); p <- prop.table(table(pats)); if (length(p) < 2) return(NA_real_); h <- -sum(p * log(p)); as.numeric(h / log(factorial(m))) }

lz_complexity <- function(x) { x <- x[is.finite(x)]; if (length(x) < 4) return(NA_real_); b <- as.integer(x > median(x, na.rm = TRUE)); if (length(unique(b)) < 2) return(0); s <- paste(b, collapse = ""); n <- nchar(s); c <- 1; i <- 1; k <- 1; l <- 1; while (TRUE) { if (l + k > n) { c <- c + 1; break }; if (substr(s, i + k - 1, i + k - 1) == substr(s, l + k - 1, l + k - 1)) { k <- k + 1 } else if (k > 1) { i <- i + 1; if (i == l) { c <- c + 1; l <- l + k; if (l > n) break; i <- 1; k <- 1 } else { k <- 1 } } else { i <- i + 1; if (i == l) { c <- c + 1; l <- l + 1; if (l > n) break; i <- 1 } } }; as.numeric(c / (n / log(n))) }


stateTable2 <- stateTable %>%
  arrange(patient, session, start_time, end_time) %>%
  group_by(patient, session) %>%
  mutate(
    bout_id = row_number(),
    prev_state = lag(state_name),
    next_state = lead(state_name),
    tf_flag = state_name %in% c("TURN", "FREEZE"),
    tf_new_cluster = tf_flag & !lag(tf_flag, default = FALSE),
    tf_cluster = if_else(tf_flag, cumsum(tf_new_cluster), NA_integer_)
  ) %>%
  ungroup()

assign_burst_to_state <- function(burst_df, state_df) {
  out <- burst_df %>%
    mutate(
      assigned_bout_id = NA_integer_,
      assigned_state_code = NA_integer_,
      assigned_state_name = NA_character_,
      assigned_state_start_time = NA_real_,
      assigned_state_end_time = NA_real_,
      assigned_state_duration_sec = NA_real_,
      assigned_tf_cluster = NA_integer_,
      prev_state = NA_character_,
      next_state = NA_character_
    )
  
  pairs <- state_df %>% distinct(patient, session) %>% arrange(patient, session)
  
  for (ii in seq_len(nrow(pairs))) {
    p <- pairs$patient[ii]
    s <- pairs$session[ii]
    st <- state_df %>% filter(patient == p, session == s) %>% arrange(start_time, end_time)
    bt_idx <- which(out$patient == p & out$session == s)
    if (length(bt_idx) == 0 || nrow(st) == 0) next
    
    mid <- out$burst_mid_time[bt_idx]
    idx <- findInterval(mid, st$start_time)
    valid_idx <- idx >= 1 & idx <= nrow(st)
    valid <- rep(FALSE, length(idx))
    valid[valid_idx] <- mid[valid_idx] <= st$end_time[idx[valid_idx]]
    
    if (any(valid)) {
      out$assigned_bout_id[bt_idx[valid]] <- st$bout_id[idx[valid]]
      out$assigned_state_code[bt_idx[valid]] <- st$state_code[idx[valid]]
      out$assigned_state_name[bt_idx[valid]] <- as.character(st$state_name[idx[valid]])
      out$assigned_state_start_time[bt_idx[valid]] <- st$start_time[idx[valid]]
      out$assigned_state_end_time[bt_idx[valid]] <- st$end_time[idx[valid]]
      out$assigned_state_duration_sec[bt_idx[valid]] <- st$duration_sec[idx[valid]]
      out$assigned_tf_cluster[bt_idx[valid]] <- st$tf_cluster[idx[valid]]
      out$prev_state[bt_idx[valid]] <- as.character(st$prev_state[idx[valid]])
      out$next_state[bt_idx[valid]] <- as.character(st$next_state[idx[valid]])
    }
  }
  out
}

burst2 <- assign_burst_to_state(burstTable, stateTable2) %>%
  filter(!is.na(assigned_state_name), assigned_state_name != "UNKNOWN")

pacth <- read_csv("~/data/4_GAIT_DATA_allpatients/combined_pac_theta-high_75.csv")
pactl <- read_csv("~/data/4_GAIT_DATA_allpatients/combined_pac_theta-low_75.csv")
pacal <- read_csv("~/data/4_GAIT_DATA_allpatients/combined_pac_alpha-low_75.csv")
pacah <- read_csv("~/data/4_GAIT_DATA_allpatients/combined_pac_alpha-high_75.csv")

# Assumes burst2 already exists with assigned_state_name, assigned_tf_cluster, burst_mid_time, and band.
cluster_info <- burst2 %>% group_by(patient, session, assigned_tf_cluster) %>% summarise(has_freeze = any(assigned_state_name == "FREEZE"), first_freeze_time = suppressWarnings(min(burst_mid_time[assigned_state_name == "FREEZE"], na.rm = TRUE)), .groups = "drop") %>% mutate(first_freeze_time = if_else(is.infinite(first_freeze_time), NA_real_, first_freeze_time))

burst_band <- burst2 %>% left_join(cluster_info, by = c("patient", "session", "assigned_tf_cluster")) %>% mutate(episodeType = case_when(assigned_state_name == "TURN" & has_freeze & burst_mid_time < first_freeze_time ~ "preFreezeTurn", assigned_state_name == "TURN" & !has_freeze ~ "stableTurn", TRUE ~ NA_character_)) %>% filter(episodeType %in% c("preFreezeTurn", "stableTurn")) %>% group_by(patient, session, episodeType, band) %>% arrange(burst_mid_time, .by_group = TRUE) %>% summarise(entropy = shannon_entropy(burst_mid_time), ibi_vec = list(diff(burst_mid_time)), .groups = "drop") %>% mutate(ibi_mean = map_dbl(ibi_vec, ~ if (length(.x) >= 1) mean(.x, na.rm = TRUE) else NA_real_), ibi_sd = map_dbl(ibi_vec, ~ if (length(.x) >= 2) sd(.x, na.rm = TRUE) else NA_real_), ibi_mad = map_dbl(ibi_vec, ~ if (length(.x) >= 2) mad(.x, constant = 1, na.rm = TRUE) else NA_real_), ibi_cv = map_dbl(ibi_vec, ~ if (length(.x) >= 2 && mean(.x, na.rm = TRUE) != 0) sd(.x, na.rm = TRUE) / mean(.x, na.rm = TRUE) else NA_real_), ibi_acf1 = map_dbl(ibi_vec, ~ if (length(.x) >= 3 && stats::sd(.x, na.rm = TRUE) > 0) cor(.x[-1], .x[-length(.x)], use = "complete.obs") else NA_real_), ibi_sampen = map_dbl(ibi_vec, ~ sample_entropy(.x)), ibi_pentropy = map_dbl(ibi_vec, ~ permutation_entropy(.x)), ibi_lz = map_dbl(ibi_vec, ~ lz_complexity(.x))) %>% select(-ibi_vec) %>% pivot_wider(names_from = band, values_from = c(entropy, ibi_mean, ibi_sd, ibi_mad, ibi_cv, ibi_acf1, ibi_sampen, ibi_pentropy, ibi_lz))

burst_all <- burst2 %>%
  left_join(cluster_info, by = c("patient", "session", "assigned_tf_cluster")) %>%
  mutate(episodeType = case_when(assigned_state_name == "TURN" & has_freeze & burst_mid_time < first_freeze_time ~ "preFreezeTurn", assigned_state_name == "TURN" & !has_freeze ~ "stableTurn", TRUE ~ NA_character_)) %>%
  filter(episodeType %in% c("preFreezeTurn", "stableTurn")) %>%
  group_by(patient, session, episodeType) %>%
  arrange(burst_mid_time, .by_group = TRUE) %>%
  summarise(
    burst_n = n(),
    burst_dur_total = sum(burst_duration_sec, na.rm = TRUE),
    mean_peak = mean(peak_amplitude, na.rm = TRUE),
    mean_amp = mean(mean_amplitude, na.rm = TRUE),
    integ_env = mean(integrated_env, na.rm = TRUE),
    ibi_vec = list(diff(burst_mid_time)),
    entropy = shannon_entropy(burst_mid_time),
    .groups = "drop"
  ) %>%
  mutate(
    ibi_mean = map_dbl(ibi_vec, ~ if (length(.x) >= 1) mean(.x, na.rm = TRUE) else NA_real_),
    ibi_sd = map_dbl(ibi_vec, ~ if (length(.x) >= 2) sd(.x, na.rm = TRUE) else NA_real_),
    ibi_mad = map_dbl(ibi_vec, ~ if (length(.x) >= 2) mad(.x, constant = 1, na.rm = TRUE) else NA_real_),
    ibi_cv = map_dbl(ibi_vec, ~ if (length(.x) >= 2 && mean(.x, na.rm = TRUE) != 0) sd(.x, na.rm = TRUE) / mean(.x, na.rm = TRUE) else NA_real_),
    ibi_acf1 = map_dbl(ibi_vec, ~ if (length(.x) >= 3 && stats::sd(.x, na.rm = TRUE) > 0) cor(.x[-1], .x[-length(.x)], use = "complete.obs") else NA_real_),
    ibi_sampen = map_dbl(ibi_vec, ~ sample_entropy(.x)),
    ibi_pentropy = map_dbl(ibi_vec, ~ permutation_entropy(.x)),
    ibi_lz = map_dbl(ibi_vec, ~ lz_complexity(.x))
  ) %>%
  select(-ibi_vec)

pactl_s <- pactl %>% group_by(patient, session, episodeType) %>% summarise(pac_theta_low = mean(mi, na.rm = TRUE), .groups = "drop")
pacth_s <- pacth %>% group_by(patient, session, episodeType) %>% summarise(pac_theta_high = mean(mi, na.rm = TRUE), .groups = "drop")
pacal_s <- pacal %>% group_by(patient, session, episodeType) %>% summarise(pac_alpha_low = mean(mi, na.rm = TRUE), .groups = "drop")
pacah_s <- pacah %>% group_by(patient, session, episodeType) %>% summarise(pac_alpha_high = mean(mi, na.rm = TRUE), .groups = "drop")

feature_df <- pactl_s %>%
  full_join(pacth_s, by = c("patient", "session", "episodeType")) %>%
  full_join(pacal_s, by = c("patient", "session", "episodeType")) %>%
  full_join(pacah_s, by = c("patient", "session", "episodeType")) %>%
  left_join(burst_all, by = c("patient", "session", "episodeType")) %>%
  left_join(burst_band, by = c("patient", "session", "episodeType")) %>%
  filter(episodeType %in% c("preFreezeTurn", "stableTurn")) %>%
  mutate(y = if_else(episodeType == "preFreezeTurn", 1L, 0L))

feature_df <- feature_df %>%
  select(
    patient, session, episodeType, y,
    starts_with("pac_"),
    burst_n, burst_dur_total, mean_peak, mean_amp, integ_env,
    entropy,
    entropy_low, entropy_high,
    ibi_mean, ibi_sd, ibi_mad, ibi_cv, ibi_acf1, ibi_sampen, ibi_pentropy, ibi_lz,
    ibi_mean_low, ibi_sd_low, ibi_mad_low, ibi_cv_low, ibi_acf1_low, ibi_sampen_low, ibi_pentropy_low, ibi_lz_low,
    ibi_mean_high, ibi_sd_high, ibi_mad_high, ibi_cv_high, ibi_acf1_high, ibi_sampen_high, ibi_pentropy_high, ibi_lz_high
  )

df <- feature_df %>% filter(!is.na(y))

# Main decoder = LOPO logistic regression; threshold classifier = sanity check.
lopo_glm <- function(dat, xvars, yvar = "y") bind_rows(lapply(unique(dat$patient), function(p) { train <- dat %>% filter(patient != p) %>% drop_na(all_of(c(yvar, xvars))); test <- dat %>% filter(patient == p) %>% drop_na(all_of(c(yvar, xvars))); if (length(unique(train[[yvar]])) < 2 || nrow(test) == 0) return(NULL); mu <- sapply(train[xvars], mean, na.rm = TRUE); sdv <- sapply(train[xvars], sd, na.rm = TRUE); sdv[!is.finite(sdv) | sdv == 0] <- 1; train[xvars] <- scale(train[xvars], center = mu, scale = sdv); test[xvars] <- scale(test[xvars], center = mu, scale = sdv); fit <- glm(as.formula(paste(yvar, "~", paste(xvars, collapse = " + "))), data = train, family = binomial()); test$score <- as.numeric(predict(fit, newdata = test, type = "response")); test$pred <- as.integer(test$score >= 0.5); test }))

lopo_threshold <- function(dat, xvar, yvar = "y") bind_rows(lapply(unique(dat$patient), function(p) { xvar <- as.character(xvar)[1]; train <- dat %>% dplyr::filter(patient != p) %>% tidyr::drop_na(dplyr::all_of(c(yvar, xvar))); test <- dat %>% dplyr::filter(patient == p) %>% tidyr::drop_na(dplyr::all_of(c(yvar, xvar))); if (length(unique(train[[yvar]])) < 2 || length(unique(train[[xvar]])) < 2 || nrow(test) == 0) return(NULL); roc_obj <- pROC::roc(train[[yvar]], train[[xvar]], quiet = TRUE); thr <- as.numeric(unlist(pROC::coords(roc_obj, x = "best", best.method = "youden", ret = "threshold"))); if (length(thr) == 0 || !is.finite(thr[1])) return(NULL); thr <- thr[1]; dir <- roc_obj$direction; test$threshold <- thr; test$direction <- dir; test$pred <- if (dir == "<") as.integer(test[[xvar]] > thr) else as.integer(test[[xvar]] < thr); test$score <- if (dir == "<") test[[xvar]] else -test[[xvar]]; test }))

decoder_summary <- function(pred_df) if (is.null(pred_df) || nrow(pred_df) == 0) data.frame(auc = NA_real_, accuracy = NA_real_, balanced_accuracy = NA_real_) else { sens <- mean(pred_df$pred[pred_df$y == 1] == 1, na.rm = TRUE); spec <- mean(pred_df$pred[pred_df$y == 0] == 0, na.rm = TRUE); data.frame(auc = as.numeric(auc(roc(pred_df$y, pred_df$score, direction = "<", quiet = TRUE))), accuracy = mean(pred_df$pred == pred_df$y, na.rm = TRUE), balanced_accuracy = mean(c(sens, spec), na.rm = TRUE)) }


# Main model grid.
glm_models <- list(entropy = c("entropy"), entropy_low = c("entropy_low"), entropy_high = c("entropy_high"), entropy_both = c("entropy_low", "entropy_high"), ibi_basic = c("ibi_cv", "ibi_mad"), ibi_extended = c("ibi_cv", "ibi_mad", "ibi_acf1", "ibi_sampen", "ibi_pentropy", "ibi_lz"), pac = c("pac_alpha_low", "pac_theta_high"), entropy_pac = c("entropy", "pac_alpha_low"), entropy_lz = c("entropy", "ibi_lz"), full = c("entropy", "ibi_cv", "ibi_mad", "pac_alpha_low", "pac_theta_high"))

glm_results <- bind_rows(lapply(names(glm_models), function(nm) decoder_summary(lopo_glm(df, glm_models[[nm]])) %>% mutate(model = nm, .before = 1))) %>% arrange(desc(auc))

# Simple threshold sanity checks. The same function works for any single feature.
thr_vars <- c("entropy", "entropy_low", "entropy_high", "ibi_cv", "ibi_mad", "ibi_acf1", "ibi_sampen", "ibi_pentropy", "ibi_lz")
thr_results <- bind_rows(lapply(thr_vars, function(v) decoder_summary(lopo_threshold(df, v)) %>% mutate(model = v, .before = 1))) %>% arrange(desc(auc))

# Main outputs for plotting or reporting.
summarise_decoder <- function(pred_df) if (is.null(pred_df) || nrow(pred_df) == 0 || length(unique(pred_df$y)) < 2) tibble::tibble(auc = NA_real_, accuracy = NA_real_, n = ifelse(is.null(pred_df), 0L, nrow(pred_df))) else { roc_obj <- pROC::roc(pred_df$y, pred_df$score, quiet = TRUE); tibble::tibble(auc = as.numeric(pROC::auc(roc_obj)), accuracy = mean(pred_df$pred == pred_df$y, na.rm = TRUE), n = nrow(pred_df)) }

run_decoder_suite <- function(dat, specs, yvar = "y") { if (is.character(specs)) { specs <- as.list(specs); names(specs) <- specs }; if (is.null(names(specs))) names(specs) <- paste0("model_", seq_along(specs)); dplyr::bind_rows(purrr::map(names(specs), function(nm) { xvars <- as.character(specs[[nm]]); missing_vars <- setdiff(c(yvar, xvars), names(dat)); if (length(missing_vars) > 0) stop("Missing variable(s): ", paste(missing_vars, collapse = ", ")); pred_glm <- lopo_glm(dat, xvars, yvar = yvar); out_glm <- summarise_decoder(pred_glm) %>% dplyr::mutate(model = nm, method = "LOPO GLM", predictors = paste(xvars, collapse = " + "), .before = 1); out_thr <- if (length(xvars) == 1) { pred_thr <- lopo_threshold(dat, xvars[1], yvar = yvar); summarise_decoder(pred_thr) %>% dplyr::mutate(model = nm, method = "Threshold", predictors = xvars[1], .before = 1) } else { tibble::tibble(model = nm, method = "Threshold", predictors = paste(xvars, collapse = " + "), auc = NA_real_, accuracy = NA_real_, n = NA_integer_) }; dplyr::bind_rows(out_glm, out_thr) })) }

specs <- list(
  entropy = "entropy",
  entropy_low = "entropy_low",
  entropy_high = "entropy_high",
  entropy_high_low = c("entropy_high", "entropy_low"),
  entropy_pac = c("entropy", "pac_alpha_low"),
  entropy_pacal = c("pac_alpha_low"),
  entropy_ibi_cvh = c("ibi_cv_high"),
  entropy_ibi_cvl = c("ibi_cv_low"),
  entropy_ibi_cv = c("ibi_cv"),
  entropy_ibi_madh = c("ibi_mad_high"),
  entropy_ibi_madl = c("ibi_mad_low"),
  entropy_ibi_mad = c("ibi_mad"),
  entropy_ibi_acf1h = c("ibi_acf1_high"),
  entropy_ibi_acf1l = c("ibi_acf1_low"),
  entropy_ibi_acf1 = c("ibi_acf1"),
  entropy_ibi_sampenh = c("ibi_sampen_high"),
  entropy_ibi_sampenl = c("ibi_sampen_low"),
  entropy_ibi_sampen = c("ibi_sampen"),
  entropy_ibi_pentropyh = c("ibi_pentropy_high"),
  entropy_ibi_pentropyl = c("ibi_pentropy_low"),
  entropy_ibi_pentropy = c("ibi_pentropy"),
  entropy_pacal = c("pac_alpha_low"),
  entropy_ibi_mad_tog = c("entropy", "ibi_mad"),
  entropy_pentropy_tog = c("entropy", "ibi_pentropy"),
  full = c("entropy", "ibi_cv", "ibi_mad", "pac_alpha_low"),
  lz = "ibi_lz"
)

# results <- run_decoder_suite(df, c("entropy", "entropy_low", "entropy_high", "ibi_lz"))
results <- run_decoder_suite(df, specs)
results %>% dplyr::arrange(method, auc) %>% print(n = 50)


### Figures
pred_entropy <- lopo_glm(df, c("entropy"))
pred_entropy_low <- lopo_glm(df, c("entropy_low"))
pred_entropy_high <- lopo_glm(df, c("entropy_high"))
roc_entropy <- pROC::roc(pred_entropy$y, pred_entropy$score, quiet = TRUE)

roc_df <- data.frame(fpr = 1 - roc_entropy$specificities, tpr = roc_entropy$sensitivities) %>% distinct() %>% arrange(fpr, tpr)
pC <- ggplot(roc_df, aes(x = fpr, y = tpr)) +
  geom_step(direction = "hv", linewidth = 1) +
  geom_abline(linetype = "dashed", color = "grey60") +
  coord_equal() +
  theme_classic() +
  annotate("text", x = 0.65, y = 0.2, label = paste0("AUC = ", round(as.numeric(pROC::auc(roc_entropy)), 3)), size = 7) + 
  labs(y = "True positive rate", x = "False positive rate", title = "") + theme(axis.text.x = element_text(size = 20), axis.text.y = element_text(size = 20), axis.title.y = element_text(size = 20), legend.title = element_text(size = 20, face = "bold"), legend.text = element_text(size = 20), plot.title = element_text(size = 20), axis.title.x = element_text(size = 20))
pC


pD <- ggplot(pred_entropy, aes(x = factor(y, levels = c(0, 1), labels = c("Stable", "Pre-freeze")), y = score)) + geom_boxplot(outlier.shape = NA, alpha = 0.25, width = 0.5) + geom_jitter(aes(shape = patient), width = 0.1, size = 2, alpha = 0.8) + theme_classic() + labs(x = NULL, y = "Predicted probability", title = "") + theme(legend.position = "none") + labs(x = "", y = "Predicted probability") + theme(axis.text.x = element_text(size = 20, face = "bold"), axis.text.y = element_text(size = 20), axis.title.y = element_text(size = 20), legend.title = element_text(size = 20, face = "bold"), legend.text = element_text(size = 20), plot.title = element_text(size = 20))
pD



# plot all
auc_prefreeze_supp <- results %>%
  filter(method == "LOPO GLM", !is.na(auc), !is.na(accuracy)) %>%
  group_by(model) %>%
  summarise(
    auc = max(auc),
    accuracy = max(accuracy),
    .groups = "drop"
  ) %>%
  arrange(desc(auc)) %>%
  mutate(model = factor(model, levels = model)) %>%
  mutate(model = recode(model,
                        entropy = "Shannon Entropy",
                        entropy_low = "Shannon entropy (low)",
                        entropy_high = "Shannon entropy (high)",
                        entropy_high_low = "Shannon entropy (both)",
                        entropy_ibi_mad_tog = "Shannon entropy + MAD",
                        entropy_pac = "Shannon entropy + PAC",
                        full = "Full model",
                        lz = "Lempel-Ziv complexity",
                        entropy_ibi_mad = "MAD",
                        entropy_ibi_sampen = "Sample entropy",
                        entropy_ibi_sampenh = "Sample entropy (high)",
                        entropy_pentropy_tog = "Shannon + Permutation entropy (both)",
                        entropy_ibi_pentropy = "Permutation entropy",
                        entropy_ibi_acf1 = "Autocorrelation",
                        entropy_pacal = "PAC alpha-low beta",
                        entropy_ibi_sampenl = "Sample entropy (low)",
                        entropy_ibi_pentropyh = "Permutation entropy (high)",
                        entropy_ibi_acf1l = "Autocorrelation (low)",
                        entropy_ibi_cv = "CV",
                        entropy_ibi_cvl = "CV (low)",
                        entropy_ibi_madl = "MAD (low)",
                        entropy_ibi_pentropyl = "Permutation entropy (low)",
                        entropy_ibi_acf1h = "Autocorrelation (high)",
                        entropy_ibi_madh = "MAD (high)",
                        entropy_ibi_cvh = "CV (high)"
  )) %>%
  pivot_longer(cols = c(auc, accuracy), names_to = "metric", values_to = "value") %>% mutate(metric = recode(metric, auc = "AUC", accuracy = "Accuracy"), metric = factor(metric, levels = c("AUC", "Accuracy")))

pS1 <- ggplot(auc_prefreeze_supp, aes(x = model, y = value, fill = metric)) +
  geom_col(width = 0.7, position = position_dodge(width = 0.75)) +
  coord_flip() +
  ylim(0, 1) +
  theme_classic() +
  theme(
    axis.text.y = element_text(size = 12),
    axis.text.x = element_text(size = 12),
    axis.title.x = element_text(size = 13),
    axis.title.y = element_blank(),
    legend.title = element_blank(),
    legend.text = element_text(size = 12)
  ) +
  labs(x = NULL, y = "Score (Pre-freeze vs. stable turns)", title = "") + 
  theme(axis.text.x = element_text(size = 20), axis.text.y = element_text(size = 20), axis.title.y = element_text(size = 20), axis.title.x = element_text(size = 20), legend.title = element_text(size = 20, face = "bold"), legend.text = element_text(size = 20), plot.title = element_text(size = 20))
pS1


### Freeze vs. turns

pac_state <- pactl %>%
  filter(episodeType %in% c("preFreezeTurn", "freeze")) %>%
  group_by(patient, session, episodeType) %>%
  summarise(pac_theta_low = mean(mi, na.rm = TRUE), .groups = "drop") %>%
  full_join(
    pacth %>%
      filter(episodeType %in% c("preFreezeTurn", "freeze")) %>%
      group_by(patient, session, episodeType) %>%
      summarise(pac_theta_high = mean(mi, na.rm = TRUE), .groups = "drop"),
    by = c("patient", "session", "episodeType")
  ) %>%
  full_join(
    pacal %>%
      filter(episodeType %in% c("preFreezeTurn", "freeze")) %>%
      group_by(patient, session, episodeType) %>%
      summarise(pac_alpha_low = mean(mi, na.rm = TRUE), .groups = "drop"),
    by = c("patient", "session", "episodeType")
  ) %>%
  full_join(
    pacah %>%
      filter(episodeType %in% c("preFreezeTurn", "freeze")) %>%
      group_by(patient, session, episodeType) %>%
      summarise(pac_alpha_high = mean(mi, na.rm = TRUE), .groups = "drop"),
    by = c("patient", "session", "episodeType")
  )

cluster_info <- burst2 %>%
  group_by(patient, session, assigned_tf_cluster) %>%
  summarise(
    has_freeze = any(assigned_state_name == "FREEZE"),
    first_freeze_time = suppressWarnings(min(burst_mid_time[assigned_state_name == "FREEZE"], na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(first_freeze_time = if_else(is.infinite(first_freeze_time), NA_real_, first_freeze_time))

burst_state <- burst2 %>%
  left_join(cluster_info, by = c("patient", "session", "assigned_tf_cluster")) %>%
  mutate(
    episodeType = case_when(
      assigned_state_name == "FREEZE" ~ "freeze",
      assigned_state_name == "TURN" & has_freeze & burst_mid_time < first_freeze_time ~ "preFreezeTurn",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(episodeType %in% c("preFreezeTurn", "freeze")) %>%
  group_by(patient, session, episodeType, band) %>%
  arrange(burst_mid_time, .by_group = TRUE) %>%
  summarise(
    burst_n = n(),
    burst_dur_total = sum(burst_duration_sec, na.rm = TRUE),
    mean_peak = mean(peak_amplitude, na.rm = TRUE),
    mean_amp = mean(mean_amplitude, na.rm = TRUE),
    integ_env = mean(integrated_env, na.rm = TRUE),
    entropy = shannon_entropy(burst_mid_time),
    ibi_vec = list(diff(burst_mid_time)),
    .groups = "drop"
  ) %>%
  mutate(
    ibi_mean = map_dbl(ibi_vec, ~ if (length(.x) >= 1) mean(.x, na.rm = TRUE) else NA_real_),
    ibi_sd = map_dbl(ibi_vec, ~ if (length(.x) >= 2) sd(.x, na.rm = TRUE) else NA_real_),
    ibi_mad = map_dbl(ibi_vec, ~ if (length(.x) >= 2) mad(.x, constant = 1, na.rm = TRUE) else NA_real_),
    ibi_cv = map_dbl(ibi_vec, ~ if (length(.x) >= 2 && mean(.x, na.rm = TRUE) != 0) sd(.x, na.rm = TRUE) / mean(.x, na.rm = TRUE) else NA_real_),
    ibi_acf1 = map_dbl(ibi_vec, ~ if (length(.x) >= 3 && stats::sd(.x, na.rm = TRUE) > 0) cor(.x[-1], .x[-length(.x)], use = "complete.obs") else NA_real_),
    ibi_sampen = map_dbl(ibi_vec, ~ sample_entropy(.x)),
    ibi_pentropy = map_dbl(ibi_vec, ~ permutation_entropy(.x)),
    ibi_lz = map_dbl(ibi_vec, ~ lz_complexity(.x))
  ) %>%
  select(-ibi_vec)

feature_state_df <- burst_state %>%
  left_join(pac_state, by = c("patient", "session", "episodeType")) %>%
  filter(episodeType %in% c("preFreezeTurn", "freeze")) %>%
  mutate(y = if_else(episodeType == "freeze", 1L, 0L)) %>%
  select(
    patient, session, episodeType, band, y,
    starts_with("pac_"),
    burst_n, burst_dur_total, mean_peak, mean_amp, integ_env,
    entropy, ibi_mean, ibi_sd, ibi_mad, ibi_cv, ibi_acf1, ibi_sampen, ibi_pentropy, ibi_lz
  )

specs_state_pac <- list(
  entropy = "entropy",
  ibi_cv = "ibi_cv",
  ibi_mad = "ibi_mad",
  ibi_cv_mad = c("ibi_cv", "ibi_mad"),
  ibi_pentropy = "ibi_pentropy",
  ibi_lz = "ibi_lz",
  pac_theta_low = "pac_theta_low",
  pac_theta_high = "pac_theta_high",
  pac_alpha_low = "pac_alpha_low",
  pac_alpha_high = "pac_alpha_high",
  entropy_pac = c("entropy", "pac_alpha_low"),
  lz_pac = c("ibi_lz", "pac_alpha_low"),
  cv_pac = c("ibi_cv", "pac_alpha_low"),
  mac_pac = c("ibi_mad", "pac_alpha_low"),
  lz_theta_low = c("ibi_lz", "pac_theta_low"),
  lz_theta_high = c("ibi_lz","pac_theta_high"),
  cv_theta_low = c("ibi_cv", "pac_theta_low"),
  cv_theta_high = c("ibi_cv","pac_theta_high"),
  mad_theta_low = c("ibi_mad", "pac_theta_low"),
  mad_theta_high = c("ibi_mad","pac_theta_high"),
  full = c("entropy", "ibi_cv", "ibi_mad", "pac_alpha_low", "pac_theta_high")
)

state_results_pac <- run_decoder_suite(feature_state_df, specs_state_pac)
state_results_pac %>% arrange(method, desc(auc)) %>% print(n=26)




## supplemental
auc_state_supp <- state_results_pac %>%
  filter(method == "LOPO GLM", !is.na(auc), !is.na(accuracy)) %>%
  group_by(model) %>%
  summarise(
    auc = max(auc),
    accuracy = max(accuracy),
    .groups = "drop"
  ) %>%
  arrange(desc(auc)) %>%
  mutate(model = factor(model, levels = model)) %>%
  mutate(model = recode(model,
                        lz_theta_high = "LZ + PAC theta-high beta",
                        lz_pac = "LZ + PAC alpha-low beta",
                        pac_alpha_low = "PAC alpha-low beta",
                        mac_pac = "MAD + PAC alpha-low beta",
                        entropy_pac = "Entropy + PAC alpha-low beta",
                        cv_pac = "CV + PAC alpha-low beta",
                        ibi_lz = "Lempel-Ziv complexity",
                        full = "Full model",
                        ibi_cv_mad = "CV + MAD",
                        mad_theta_high = "MAD + PAC theta-high beta",
                        ibi_mad = "MAD",
                        cv_theta_high = "CV + PAC theta-high beta",
                        ibi_pentropy = "Permutation entropy",
                        cv_theta_low = "CV + PAC theta-low beta",
                        entropy = "Shannon entropy",
                        ibi_cv = "CV",
                        pac_theta_low = "PAC theta-low beta",
                        lz_theta_low = "LZ + PAC theta-low beta",
                        pac_theta_high = "PAC theta-high beta",
                        mad_theta_low = "MAD + PAC theta-low beta",
                        pac_alpha_high = "PAC alpha-high beta"
  )) %>%
  pivot_longer(cols = c(auc, accuracy), names_to = "metric", values_to = "value") %>% mutate(metric = recode(metric, auc = "AUC", accuracy = "Accuracy"), metric = factor(metric, levels = c("AUC", "Accuracy")))

pS2 <- ggplot(auc_state_supp, aes(x = model, y = value, fill = metric)) +
  geom_col(width = 0.7, position = position_dodge(width = 0.75)) +
  coord_flip() +
  ylim(0, 1) +
  theme_classic() +
  labs(x = NULL, y = "Score (Freeze vs. pre-freeze)") + 
  theme(axis.text.x = element_text(size = 20), axis.text.y = element_text(size = 20), axis.title.y = element_text(size = 20), axis.title.x = element_text(size = 20), legend.title = element_text(size = 20, face = "bold"), legend.text = element_text(size = 20), plot.title = element_text(size = 20))
pS2



###################################################################################################





