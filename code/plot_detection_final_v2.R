library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(readr)
library(janitor)
options(tibble.width = Inf)
library(ggh4x)
library(patchwork)
library(dplyr)
library(ggplot2)
library(forcats)


# --- 1) Load data ---
path <- "data/Sewage TAC_data_three rounds.xlsx"
df <- read_excel(path, sheet = "TAC_Data") %>%
    mutate(date_sample = as.Date(date_sample))

tax <- read_csv("data/TAC_taxonomies_with_closest_match.csv") |>
    clean_names() |>
    select(-taxonomic_group) |>
    rename(taxonomic_group = group)


# --- 2) Assign round by sample date ---
df <- df %>%
    mutate(
        round_by_date = case_when(
            date_sample >= as.Date("2021-11-08") & date_sample <= as.Date("2022-07-19") ~ "Round 1",
            date_sample >= as.Date("2022-08-15") & date_sample <= as.Date("2022-09-15") ~ "Round 2",
            date_sample >= as.Date("2023-05-22") & date_sample <= as.Date("2023-07-24") ~ "Round 3",
            TRUE ~ NA_character_
        )
    ) %>%
    filter(!is.na(round_by_date))

# --- 3) Convert to tall format (one row per pathogen per sample) ---
meta_cols <- c("keps_site", "town", "uc", "date_sample", "keps_id", "LAB_SAMPLE_ID", "sample_type", "round", "round_by_date")
target_cols <- setdiff(names(df), meta_cols)

long <- df %>%
    pivot_longer(
        cols = all_of(target_cols),
        names_to = "pathogen",
        values_to = "result_raw",
        values_transform = list(result_raw = as.character)
    )

# --- 4) Merge with taxonomy and filter to pathogens with a final_name ---
long <- long %>%
    left_join(tax, by = c("pathogen" = "closest_match")) %>%
    filter(!is.na(final_name) & final_name != "")

# helper: Ct <= 35 is positive; everything else (Und/NA/blank/etc.) is not positive
is_pos <- function(x) {
    x_chr <- str_trim(as.character(x))
    ct <- suppressWarnings(as.numeric(x_chr))
    !is.na(ct) & ct <= 35
}

# --- 5) Define "positive" and collapse to final_name per sample ---
long <- long %>%
    mutate(positive = is_pos(result_raw))

# Choose the unique sample ID column used to count total samples
id_col <- if ("keps_id" %in% names(long)) "keps_id" else "LAB_SAMPLE_ID"

# Collapse: if ANY pathogen sharing a final_name is positive within a sample, it's positive
long <- long %>%
    group_by(across(all_of(c(meta_cols, "final_name", "taxonomic_group", "column")))) %>%
    summarise(positive = any(positive, na.rm = TRUE), .groups = "drop")

# --- 6) Total samples per site per round, then site-level positives ---
site_weights <- long %>%
    group_by(round_by_date, keps_site) %>%
    summarise(
        n_total_site = n_distinct(.data[[id_col]]),
        .groups = "drop"
    )

site_level <- long %>%
    group_by(round_by_date, keps_site, final_name) %>%
    summarise(
        pos_site = sum(positive, na.rm = TRUE),
        .groups = "drop"
    ) %>%
    left_join(site_weights, by = c("round_by_date", "keps_site")) %>%
    mutate(
        p_site = pos_site / n_total_site
    )

# --- 7) Weighted mean across sites + cluster bootstrap CI (resample sites) ---
weighted_mean <- function(dat) {
    sum(dat$pos_site) / sum(dat$n_total_site)
}

boot_ci_sites <- function(dat, B = 2000, conf = 0.95) {
    # dat has ONE ROW per site for a given (round, pathogen)
    n_sites <- nrow(dat)
    p_hat <- weighted_mean(dat)

    if (n_sites <= 1) {
        return(c(lower = p_hat, upper = p_hat))
    }

    boot_vals <- replicate(B, {
        idx <- sample.int(n_sites, size = n_sites, replace = TRUE)
        sum(dat$pos_site[idx]) / sum(dat$n_total_site[idx])
    })

    alpha <- (1 - conf) / 2
    c(
        lower = as.numeric(quantile(boot_vals, alpha, na.rm = TRUE)),
        upper = as.numeric(quantile(boot_vals, 1 - alpha, na.rm = TRUE))
    )
}

set.seed(123)

summ <- site_level %>%
    group_by(round_by_date, final_name) %>%
    group_modify(~ {
        p_hat <- weighted_mean(.x)
        ci <- boot_ci_sites(.x, B = 2000, conf = 0.95)

        tibble(
            n_sites   = nrow(.x),
            n_total   = sum(.x$n_total_site, na.rm = TRUE),
            pos_total = sum(.x$pos_site, na.rm = TRUE),
            mean_p_wt = p_hat,
            lower     = unname(ci["lower"]),
            upper     = unname(ci["upper"])
        )
    }) %>%
    ungroup() %>%
    mutate(
        mean_pct = 100 * mean_p_wt,
        lower_pct = 100 * lower,
        upper_pct = 100 * upper,
        round_by_date = factor(round_by_date, levels = c("Round 1", "Round 2", "Round 3"))
    )

# # Order pathogens by overall mean for readability
# path_order <- summ %>%
#     group_by(pathogen) %>%
#     summarise(overall = mean(mean_pct), .groups = "drop") %>%
#     arrange(overall) %>%
#     pull(pathogen)

# summ <- summ %>% mutate(pathogen = factor(pathogen, levels = path_order))

# --- 8) Plot ---
# ggplot(summ, aes(x = mean_pct, y = pathogen, color = round_by_date)) +
#     geom_point(position = position_dodge(width = 0.6), size = 2) +
#     geom_errorbarh(aes(xmin = lower_pct, xmax = upper_pct),
#         position = position_dodge(width = 0.6),
#         height = 0.2, linewidth = 0.6
#     ) +
#     scale_x_continuous(limits = c(0, 100), labels = function(x) paste0(x, "%")) +
#     labs(
#         x = "Detection rate (% positive), weighted by total samples per site (Ct ≤ 35)",
#         y = NULL,
#         color = "Round"
#     ) +
#     theme_minimal(base_size = 12) +
#     theme(panel.grid.major.y = element_blank())


# ---- 9) Join taxonomy onto summary ----
tax_lookup <- long %>%
    distinct(final_name, taxonomic_group) %>%
    select(taxonomic_group, final_name)

summ2 <- summ %>%
    left_join(tax_lookup, by = "final_name") %>%
    mutate(
        final_name = factor(as.character(final_name),
            levels = sort(unique(as.character(final_name)), decreasing = TRUE)
        ),
        round_by_date = factor(round_by_date, levels = c("Round 3", "Round 2", "Round 1"))
    )


# --- 10) Plot ---
dodge_width <- 0.5

plot_one_group <- function(dat, group_name) {
    # ensure consistent ordering within this group
    dat <- dat %>%
        mutate(
            final_name = factor(as.character(final_name),
                levels = sort(unique(as.character(final_name)), decreasing = TRUE)
            )
        )

    # facet-aware bands for THIS group
    bands_g <- dat %>%
        distinct(final_name) %>%
        arrange(final_name) %>%
        mutate(
            y = as.numeric(final_name),
            ymin = y - 0.5,
            ymax = y + 0.5,
            band = y %% 2
        )

    ggplot(dat, aes(x = mean_pct, y = final_name, color = round_by_date)) +
        geom_rect(
            data = bands_g,
            aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax, fill = factor(band)),
            inherit.aes = FALSE,
            alpha = 0.12
        ) +
        scale_fill_manual(values = c("0" = "white", "1" = "grey70"), guide = "none") +
        geom_errorbarh(
            aes(xmin = lower_pct, xmax = upper_pct),
            position = position_dodge(width = dodge_width),
            height = 0.0, linewidth = 0.7
        ) +
        geom_point(position = position_dodge(width = dodge_width), size = 1.6) +
        scale_x_continuous(limits = c(0, 100), labels = \(x) paste0(x, "%")) +
        scale_color_manual(values = c("Round 1" = "#E76F51", "Round 2" = "#2A9D8F", "Round 3" = "#264653")) +
        # scale_color_manual(values = c("Round 1" = "#264653", "Round 2" = "#2A9D8F", "Round 3" = "#E76F51")) +
        labs(title = group_name, x = NULL, y = NULL, color = "Round") +
        theme_minimal(base_size = 11) +
        theme(
            plot.title = element_text(face = "bold", hjust = 0, margin = margin(b = 6)),
            panel.grid.major.y = element_blank(),
            panel.grid.minor = element_blank(),
            legend.position = "none" # we’ll collect one legend later
        )
}


# Split into plots
groups <- sort(unique(summ2$taxonomic_group))
plots <- lapply(groups, function(g) plot_one_group(filter(summ2, taxonomic_group == g), g))

# Heights proportional to number of pathogens in each group (=> consistent band thickness)
heights <- sapply(groups, function(g) n_distinct(summ2$final_name[summ2$taxonomic_group == g]))

# # Stack and collect legend at bottom
# final_plot <- wrap_plots(plots, ncol = 1, heights = heights) +
#     plot_layout(guides = "collect") &
#     theme(legend.position = "bottom") &
#     labs(x = "Detection rate (% positive)")

# final_plot


# Hide x-axis elements for all panels except the last (bottom)
for (i in seq_along(plots)) {
    if (i < length(plots)) {
        plots[[i]] <- plots[[i]] +
            theme(
                axis.title.x = element_blank(),
                axis.text.x  = element_blank(),
                axis.ticks.x = element_blank()
            )
    }
}

final_plot <- wrap_plots(plots, ncol = 1, heights = heights) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")

# Add a single global x-axis label (applies visually at bottom)
final_plot <- final_plot &
    labs(x = "Detection rate (% positive)") &
    guides(color = guide_legend(reverse = TRUE))

final_plot
# Save as PNG
ggsave(
    filename = "results/mean_detection_banded_stacked_subset.png",
    plot = final_plot,
    width = 6, height = 8, units = "in",
    dpi = 300,
    bg = "white"
)
