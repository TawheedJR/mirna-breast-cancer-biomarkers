# =============================================================================
# miRNA set enrichment of the DEMs with TAM 2.0, with corrected p-values
#
# results/tam2_raw_output.tsv is TAM 2.0's own output (http://www.lirmed.com/tam2/,
# Analysis, overrepresentation, default background, set size >= 2) for the
# list in results/dems_for_tam.txt, submitted on 2026-12-05.
#
# TAM 2.0 reports P(X > k) instead of P(X >= k) for its hypergeometric test.
# That understates every p-value, and gives exactly 0 to any set whose members
# are all in the list (for example 2 of 2), which floods the top of its ranking
# with tiny sets. This script recomputes P(X >= k) from TAM's own counts and
# applies Benjamini-Hochberg within each TAM category.
#
# Run from the repository root:  Rscript R/tam_enrichment.R
# =============================================================================

suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

raw <- read.delim("results/tam2_raw_output.tsv", check.names = FALSE, stringsAsFactors = FALSE)
n_list <- length(readLines("results/dems_for_tam.txt"))

raw$Set_size <- round(raw$Count / raw$Percent)
# TAM's fold is (k / n) / (K / N), so its background size N is fold * K * n / k
N_bg <- round(median(raw$Fold * raw$Set_size * n_list / raw$Count))
cat("TAM background:", N_bg, "miRNAs; input list:", n_list, "\n")

# Check the diagnosis: P(X > k) reproduces TAM's own p-values
p_tam_rule <- phyper(raw$Count, raw$Set_size, N_bg - raw$Set_size, n_list, lower.tail = FALSE)
ok <- raw$Percent < 1 & raw$`P-value` > 1e-280
cat("Max |log10| gap between TAM and P(X > k):",
    signif(max(abs(log10(p_tam_rule[ok]) - log10(raw$`P-value`[ok]))), 3), "\n")

raw$P_value <- phyper(raw$Count - 1, raw$Set_size, N_bg - raw$Set_size, n_list, lower.tail = FALSE)
raw$FDR <- ave(raw$P_value, raw$Category, FUN = function(p) p.adjust(p, "BH"))

enr <- raw[order(raw$Category, raw$P_value),
           c("Category", "Term", "Count", "Set_size", "Fold", "P_value", "FDR", "miRNA")]
names(enr)[names(enr) == "miRNA"] <- "DEMs_in_set"
write.csv(enr, "results/tam2_enrichment.csv", row.names = FALSE)
cat("Terms with FDR < 0.05 by category:\n")
print(table(enr$Category[enr$FDR < 0.05]))

top_terms <- function(cat, col) {
  d <- head(enr[enr$Category == cat & enr$Count >= 5, ], 10)
  d$Term <- factor(sprintf("%s (%d)", d$Term, d$Count), levels = rev(sprintf("%s (%d)", d$Term, d$Count)))
  ggplot(d, aes(-log10(FDR), Term)) + geom_col(fill = col) +
    labs(title = sprintf("Top 10 %s terms", tolower(cat)), x = expression(-log[10]~"FDR"), y = NULL,
         subtitle = "Number of DEMs in each set in brackets") +
    theme_minimal(base_size = 11)
}
ggsave("results/figures/tam2_enrichment.png",
       top_terms("Function", "#1E8449") / top_terms("Disease", "#7D3C98"),
       width = 8, height = 8, dpi = 200)
cat("Done.\n")
