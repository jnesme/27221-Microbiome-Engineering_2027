#!/usr/bin/env Rscript
# Heatmap of MAG detection across samples, grouped by host / inoculum / compartment.
# Used in Module 2 Session 3 (part B1). Runs in the Module 1 R environment.
#
# usage: Rscript plot_detection_heatmap.R detection.txt sample_overview.tsv out.png [threshold]
#   detection.txt        anvi-summarize bins_across_samples/detection.txt (bins x samples)
#   sample_overview.tsv  columns: sample, alias, host, inoculum, compartment (others ignored)
#   threshold            detection at or above which a MAG counts as present (default 0.5)
suppressPackageStartupMessages({ library(tidyverse) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: plot_detection_heatmap.R detection.txt sample_overview.tsv out.png [threshold]")
threshold <- if (length(args) >= 4) as.numeric(args[4]) else 0.5

det <- read_tsv(args[1], show_col_types = FALSE)
colnames(det)[1] <- "bin"
samples <- read_tsv(args[2], show_col_types = FALSE)

long <- det %>%
  pivot_longer(-bin, names_to = "sample", values_to = "detection") %>%
  left_join(samples, by = "sample") %>%
  mutate(group = paste(host, inoculum, compartment, sep = "_"),
         label = coalesce(alias, sample),
         present = detection >= threshold)

missing <- setdiff(unique(long$sample), samples$sample)
if (length(missing) > 0) warning("Samples without metadata: ", paste(missing, collapse = ", "))

# order MAGs by how many samples they are present in
bin_order <- long %>% group_by(bin) %>% summarise(n = sum(present)) %>% arrange(n) %>% pull(bin)
long <- long %>% mutate(bin = factor(bin, levels = bin_order))

p <- ggplot(long, aes(x = label, y = bin, fill = detection)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  geom_point(data = filter(long, present), shape = 16, size = 0.6, colour = "white") +
  scale_fill_viridis_c(limits = c(0, 1), name = "Detection") +
  facet_grid(. ~ group, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = NULL,
       title = "MAG detection across samples",
       subtitle = paste0("white dot = present (detection >= ", threshold, ")")) +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        strip.text.x = element_text(angle = 90),
        panel.spacing = unit(0.1, "lines"))

ggsave(args[3], p, width = max(8, 0.18 * n_distinct(long$sample) + 3),
       height = max(4, 0.2 * n_distinct(long$bin) + 2), dpi = 150)

# also print a presence table per group, for the students' notes
long %>% group_by(bin, group) %>% summarise(present_in = paste0(sum(present), "/", n()), .groups = "drop") %>%
  pivot_wider(names_from = group, values_from = present_in) %>%
  arrange(desc(bin)) %>% print(n = Inf, width = Inf)
cat("\nWrote", args[3], "\n")
