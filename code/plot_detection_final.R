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


library(dplyr)
library(stringr)

# helper: Ct <= 35 is positive; everything else (Und/NA/blank/etc.) is not positive
is_pos <- function(x) {
    x_chr <- str_trim(as.character(x))
    ct <- suppressWarnings(as.numeric(x_chr))
    !is.na(ct) & ct <= 35
}

# --- Collapse polio targets (sample-level OR across members) ---
df <- df %>%
    mutate(
        # PANPV + PANPVMDF -> PANPV
        PANPV = is_pos(PANPV) | is_pos(PANPVMDF),

        # PV2 + PV2MDF -> PV2
        PV2 = is_pos(PV2) | is_pos(PV2MDF),

        # WPV1 + WEAFWPV1 -> WPV1
        WPV1 = is_pos(WPV1) | is_pos(WEAFWPV1),

        # AFRWPV3 + AFRWPV3MDF + SOASWPV3 + SOASWPV3MDF + WPV3MDF -> WPV3
        WPV3 = is_pos(AFRWPV3) | is_pos(AFRWPV3MDF) |
            is_pos(SOASWPV3) | is_pos(SOASWPV3MDF) |
            is_pos(WPV3MDF)
    ) %>%
    # drop the component columns so they don't appear as separate pathogens later
    select(
        -PANPVMDF, -PV2MDF, -WEAFWPV1,
        -AFRWPV3, -AFRWPV3MDF, -SOASWPV3, -SOASWPV3MDF, -WPV3MDF
    )

# OPTIONAL: exclude Sites 5 and 6 for Round 1 (fill in real codes)
# df <- df %>% filter(!(round_by_date == "Round 1" & keps_site %in% c("SITE5_CODE","SITE6_CODE")))

# Choose the unique sample ID column used to count total samples
id_col <- if ("keps_id" %in% names(df)) "keps_id" else "LAB_SAMPLE_ID"

# --- 3) Total samples collected per site per round (THIS is the denominator/weight) ---
site_weights <- df %>%
    group_by(round_by_date, keps_site) %>%
    summarise(
        n_total_site = n_distinct(.data[[id_col]]),
        .groups = "drop"
    )

# --- 4) Identify pathogen columns ---
meta_cols <- c("keps_site", "town", "uc", "date_sample", "keps_id", "LAB_SAMPLE_ID", "sample_type", "round", "round_by_date")
target_cols <- setdiff(names(df), meta_cols)

# OPTIONAL: drop controls
controls_to_drop <- c("MS2", "MS22", "PHHV", "PHHV2", "SHV", "SHV23840SESK", "S")
target_cols <- setdiff(target_cols, controls_to_drop)

# --- 5) Long format + define "positive"
# Rule: Ct <= 35 is positive. Everything else (Und, NA, blanks, Ct>35) is NOT positive.
polio_grouped <- c("PANPV", "PV2", "WPV1", "WPV3")

long <- df %>%
    select(all_of(meta_cols), all_of(target_cols)) %>%
    pivot_longer(
        cols = all_of(target_cols),
        names_to = "pathogen",
        values_to = "result_raw",
        values_transform = list(result_raw = as.character) # <- KEY FIX
    ) %>%
    mutate(
        positive = case_when(
            pathogen %in% polio_grouped ~ stringr::str_to_lower(result_raw) == "true",
            TRUE ~ is_pos(result_raw) # everything else: Ct<=35
        )
    )

# --- 6) Site-level positives per pathogen, then site-level proportion using TOTAL samples ---
site_level <- long %>%
    group_by(round_by_date, keps_site, pathogen) %>%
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
    group_by(round_by_date, pathogen) %>%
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


# ---- 9) Join taxonomy onto your summary ----
tax <- read_csv("data/TAC_taxonomies_with_closest_match.csv")

# Join: summ$pathogen  -> tax2$`Closest match`
summ2 <- summ %>%
    mutate(pathogen_chr = as.character(pathogen)) %>%
    left_join(
        tax %>%
            transmute(
                pathogen_chr = `Closest match`,
                taxonomic_group = `Taxonomic group`,
                taxonomy_column = Column
            ),
        by = "pathogen_chr"
    ) %>%
    mutate(
        taxonomic_group = coalesce(taxonomic_group, "Unclassified")
    ) %>%
    filter(pathogen_chr != "PV2-CDC") %>%
    filter(pathogen_chr != "PV2")

# Optional: see which assay columns weren't classified (or didn't match)
summ2 %>%
    filter(taxonomic_group == "Unclassified") %>%
    distinct(pathogen_chr) %>%
    arrange(pathogen_chr)

summ2 <- summ2 %>%
    mutate(
        taxonomy_column = factor(as.character(taxonomy_column),
            levels = sort(unique(as.character(taxonomy_column)), decreasing = TRUE)
        )
    )
summ2 <- summ2 %>%
    mutate(
        round_by_date = factor(round_by_date, levels = c("Round 3", "Round 2", "Round 1"))
    )



# --- 10) Plot ---
dodge_width <- 0.65

plot_one_group <- function(dat, group_name) {
    # ensure consistent ordering within this group
    dat <- dat %>%
        mutate(
            taxonomy_column = factor(as.character(taxonomy_column),
                levels = sort(unique(as.character(taxonomy_column)), decreasing = TRUE)
            )
        )

    # facet-aware bands for THIS group
    bands_g <- dat %>%
        distinct(taxonomy_column) %>%
        arrange(taxonomy_column) %>%
        mutate(
            y = as.numeric(taxonomy_column),
            ymin = y - 0.5,
            ymax = y + 0.5,
            band = y %% 2
        )

    ggplot(dat, aes(x = mean_pct, y = taxonomy_column, color = round_by_date)) +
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
# Make sure round order is correct globally
summ2 <- summ2 %>%
    mutate(round_by_date = factor(round_by_date, levels = c("Round 3", "Round 2", "Round 1")))

# Split into plots
groups <- sort(unique(summ2$taxonomic_group))
plots <- lapply(groups, function(g) plot_one_group(filter(summ2, taxonomic_group == g), g))

# Heights proportional to number of pathogens in each group (=> consistent band thickness)
heights <- sapply(groups, function(g) n_distinct(summ2$taxonomy_column[summ2$taxonomic_group == g]))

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
    filename = "results/mean_detection_banded_stacked.png",
    plot = final_plot,
    width = 10, height = 14, units = "in",
    dpi = 300,
    bg = "white"
)
