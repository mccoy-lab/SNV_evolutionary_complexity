#!/usr/bin/env Rscript

# Load packages
suppressMessages(library(tidyverse))
suppressMessages(library(ggplot2))
suppressMessages(library(cowplot))
suppressMessages(library(patchwork))

# Read commandline arguments
cat("Reading commandline arguments...\n")
args <- commandArgs(trailingOnly = TRUE)
input_af <- args[1]
input_query_stats <- args[2]
input_sensitivity <- args[3]
input_psc <- args[4]
output_tsv <- args[5]
output_jpg <- args[6]

# Load & prep data
cat("Loading and preparing data...\n")
af <- read_tsv(input_af)
vaf.df <- read_tsv(input_query_stats)
vaf.df <- vaf.df %>% 
                mutate(AD = as.integer(round(DP * VAF)),
                        exp_AD = as.integer(round(DP * 0.5)))

sens <- read_tsv(input_sensitivity)
psc <- read_tsv(input_psc) %>%
        dplyr::select(3, 6, 10)
colnames(psc) <- c("sample", "nHets","varDP")
psc_sens.df <- left_join(psc, sens)

# LRT using Wilks' theorem
cat("Performing likelihood ratio test on VAF distributions...\n")
lrt <- lapply(psc_sens.df$sample, function(x) {
        df <- vaf.df %>% filter(sample == x)
        obs_AD <- df$AD
        trials <- df$DP
        logL_null <- sum(dbinom(x = obs_AD, 
                                size = trials, 
                                prob = 0.5, 
                                log = TRUE))
        logL_alt <- sum(dbinom(x = obs_AD,
                                size = trials,
                                prob = mean(obs_AD/trials),
                                log = TRUE))
        ratio_stat <- -2 * (logL_null - logL_alt)
        degf <- length(trials) - 1
        pval <- pchisq(ratio_stat, degf, lower.tail = FALSE)
        out.df <- data.frame(sample = x,
                             logL_null = logL_null,
                             logL_alt = logL_alt,
                             ratio_stat = ratio_stat,
                             degf = degf,
                             LRT.p = pval)
        return(out.df)
}) %>% bind_rows()

write_tsv(lrt, output_tsv)

# Plot AFS
cat("Plotting allele frequency spectrum...\n")
g1 <- ggplot(af, aes(x = AF)) +
        geom_histogram(aes(y = after_stat(count) / 1000),
                        binwidth = 0.01, 
                        fill = "black", 
                        color = "transparent") +
        scale_x_continuous(limits = c(0, 1)) +
        theme_cowplot() +
        theme(axis.text = element_text(size = 6)) +
        labs(x = "AF", y = "Count (thousands)")

# Plot VAF distribution per sample
cat("Plotting VAF distribution per sample...\n")
g2 <- ggplot(vaf.df, aes(x = sample, y = VAF)) +
        geom_boxplot(outlier.alpha = 0, fill = "gray90") +
        geom_hline(yintercept = 0.5, linetype = 2, color = "#1d1d72") +
        geom_hline(yintercept = c(0.33, 0.66),
                        linetype = 2,
                        color = "#2c9c44") +
        geom_hline(yintercept = c(0.25, 0.75),
                        linetype = 2,
                        color = "#ff0000") +
        scale_y_continuous(breaks = c(0, 0.25, 0.33, 0.5, 0.66, 0.75, 1)) +
        theme_cowplot() +
        theme(axis.text.x = element_text(angle = 90, 
                                        hjust = 1, 
                                        vjust = 0.5, 
                                        size = 6)) +
        labs(x = "Sample", y = "VAF")

# Plot VAF x DP heat diagram
cat("Plotting VAF x DP heat diagram...\n")
g3 <- ggplot(vaf.df, aes(x = VAF, y = DP)) +
        geom_bin2d(aes(fill = after_stat(ndensity))) +
        scale_fill_viridis_c(option = "magma", guide = "none") +
        scale_y_continuous(breaks = seq(0, max(vaf.df$DP), by = 10)) +
        theme_cowplot() +
        theme(panel.background = element_rect(fill = "black"),
                axis.text = element_text(size = 6)) +
        labs(x = "VAF", y = "DP")

# Plot relationship between sensitivity and PSC nHets
cat("Plotting relationship between sensitivity and nHets...\n")
g4 <- ggplot(psc_sens.df, aes(x = nHets, y = sensitivity)) +
        geom_point(alpha = 0.75) +
        scale_y_continuous(limits = c(0, 1)) +
        scale_x_continuous(limits = c(0, max(psc_sens.df$nHets))) +
        theme_cowplot() +
        theme(axis.text = element_text(size = 6)) +
        labs(x = "HET sites per sample (count)", y = "Sample sensitivity")

# Plot QQ underyling VAF LRT
cat("Plotting VAF LRT...\n")
g5 <- ggplot(vaf.df, aes(x = AD, y = exp_AD)) +
        facet_wrap(~sample, scales = "free") +
        stat_density_2d(aes(fill = after_stat(ndensity)),
                        geom = "raster", 
                        contour = F) +
        geom_abline(intercept = 0, 
                        slope = 1, 
                        color = "white", 
                        linewidth = 0.1) +
        scale_fill_viridis_c(option = "magma", guide = "none") +
        expand_limits(x = 0, y = 0) +
        theme_cowplot() +
        theme(panel.background = element_rect(fill = "black"),
                strip.background = element_blank(),
                strip.text = element_text(size = 6, face = "bold"),
                axis.text = element_blank(),
                axis.ticks = element_blank(),
                axis.line = element_blank()) +
        labs(x = "Observed vAD", y = "Expected vAD")

# Merge plots and save
cat("Merging plots and saving...\n")
g <- ((g2 / g5 + plot_layout(heights = c(1, 3))) |
        (g3 / g4 / g1 + plot_layout(heights = c(2, 1, 1)))) +
        plot_layout(ncol = 2, widths = c(2, 1)) +
        plot_annotation(tag_levels = 'A') &
        theme(axis.title = element_text(size = 10))
ggsave(g,file = output_jpg, width = 15, height = 10, dpi = 300)
