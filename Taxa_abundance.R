# ----------------------------
# 📦 Load packages
# ----------------------------
suppressPackageStartupMessages({
  library(phyloseq)
  library(ggplot2)
  library(vegan)
  library(ComplexHeatmap)
  library(circlize)
  library(dplyr)
  library(scales)
})

# ----------------------------
# 1. Load phyloseq object
# ----------------------------
physeq_obj <- readRDS("/home/bioinfo/bioinfo/vaginal_microbiome/phyloseq_object.rds")

cat("✅ Loaded phyloseq object with:\n")
cat(" Samples:", nsamples(physeq_obj), "\n")
cat(" Taxa:", ntaxa(physeq_obj), "\n")
cat(" Taxonomic ranks:", rank_names(physeq_obj), "\n\n")

# ----------------------------
# Function: Barplot (Top 20 + "Other")
# ----------------------------
plot_tax_bar_top20 <- function(phy, rank_level, palette = "Paired") {
  # Collapse to rank
  phy_glom <- tax_glom(phy, taxrank = rank_level)
  # Relative abundance
  phy_rel  <- transform_sample_counts(phy_glom, function(x) x / sum(x))
  
  # Compute top 20 taxa
  taxa_abund <- taxa_sums(phy_rel)
  top20_taxa <- names(sort(taxa_abund, decreasing = TRUE)[1:30])
  
  # Mark others as "Other"
  tax_table(phy_rel)[!(taxa_names(phy_rel) %in% top20_taxa), rank_level] <- "Other"
  
  # Collapse again with "Other"
  phy_final <- tax_glom(phy_rel, taxrank = rank_level)
  
  # Generate enough colors (≥ number of taxa)
  n_taxa <- length(unique(tax_table(phy_final)[, rank_level]))
  custom_colors <- colorRampPalette(RColorBrewer::brewer.pal(12, "Paired"))(n_taxa)
  
  # Plot
  p <- plot_bar(phy_final, fill = rank_level) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
    scale_fill_manual(values = custom_colors) +
    theme_minimal(base_size = 16) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
      axis.text.y = element_text(size = 12),
      axis.title = element_text(size = 14, face = "bold"),
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      legend.title = element_text(size = 13, face = "bold"),
      legend.text = element_text(size = 11)
    ) +
    ylab("Relative Abundance (%)") +
    xlab("Samples") +
    ggtitle(paste("Top 30 taxa at", rank_level, "level"))
  return(p)
}

# ----------------------------
# Function: Highlight a specific Genus
# ----------------------------
highlight_genus <- function(phy, target_genus, rank_level = "Genus") {
  pg <- tax_glom(phy, taxrank = rank_level)
  pg_rel <- transform_sample_counts(pg, function(x) x / sum(x))
  
  # Prepare fill variable (target genus vs "Other")
  tt <- as.data.frame(tax_table(pg_rel))
  tgt_idx <- grepl(paste0("(^|;|g__)", target_genus, "$"), tt[[rank_level]], ignore.case = TRUE)
  tt$Fill <- ifelse(tgt_idx, tt[[rank_level]], "Other")
  tax_table(pg_rel) <- as.matrix(tt)
  
  # Collapse again to make "Other" one group
  pg_final <- tax_glom(pg_rel, taxrank = "Fill")
  
  # Plot
  plot_bar(pg_final, fill = "Fill") +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
    theme_minimal(base_size = 14) +
    labs(
      title = paste("Highlighting", target_genus, "within total community"),
      x = "Samples", y = "Relative abundance (%)"
    )
}

# ----------------------------
# 3. Generate barplots
# ----------------------------
p_phylum  <- plot_tax_bar_top20(physeq_obj, "Phylum", palette = "Set2")
p_class   <- plot_tax_bar_top20(physeq_obj, "Class", palette = "Dark2")
p_genus   <- plot_tax_bar_top20(physeq_obj, "Genus", palette = "Paired")
p_species <- plot_tax_bar_top20(physeq_obj, "Species", palette = "Accent")

# ----------------------------
# 4. Plot results
# ----------------------------
print(p_species)
print(p_genus)
print(p_class)
print(p_phylum)

# ----------------------------
# 5. Example: Highlight specific genus (edit target)
# ----------------------------
highlight_genus(physeq_obj, "Lactobacillus")
# You can replace "Lactobacillus" with any other genus name e.g. "Gardnerella" or "Prevotella"
