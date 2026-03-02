library(dplyr)
library(ggplot2)

# Choose an ID column to count unique samples
id_col <- if ("keps_id" %in% names(df)) "keps_id" else "LAB_SAMPLE_ID"

# Samples per site per round
n_site_round <- df %>%
    filter(!is.na(round_by_date)) %>%
    group_by(round_by_date, keps_site) %>%
    summarise(
        n_samples = n_distinct(.data[[id_col]]),
        .groups = "drop"
    ) %>%
    arrange(round_by_date, desc(n_samples))

# Print the table
n_site_round

# Quick summary per round (min/median/max etc.)
n_site_round %>%
    group_by(round_by_date) %>%
    summarise(
        n_sites = n(),
        total_samples = sum(n_samples),
        min = min(n_samples),
        p25 = quantile(n_samples, 0.25),
        median = median(n_samples),
        mean = mean(n_samples),
        p75 = quantile(n_samples, 0.75),
        max = max(n_samples),
        .groups = "drop"
    )

# Optional: visualize distribution of sample counts per site by round
ggplot(n_site_round, aes(x = n_samples, y = round_by_date)) +
    geom_boxplot() +
    labs(x = "Samples per site (unique sample IDs)", y = NULL) +
    theme_minimal(base_size = 12)

# Optional: show per-site counts as a dot plot
ggplot(n_site_round, aes(x = n_samples, y = keps_site)) +
    geom_point() +
    facet_wrap(~round_by_date, scales = "free_y") +
    labs(x = "Samples per site (unique sample IDs)", y = "Site") +
    theme_minimal(base_size = 12)
