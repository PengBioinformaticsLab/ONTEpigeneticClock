library(tidyverse)
library(Biostrings)
library(GenomicRanges)
library(Rsamtools)

# Paths provided in your snippet
tiles_100kb_path <- "04_regional_clock/ref/tiles_100kb.bed"
tiles_10kb_path  <- "04_regional_clock/ref/tiles_10kb.bed"
ref_path         <- "/N/slate/stevbroo/fasta_reference_COGA/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna"

# Initialize the reference genome pointer
fa <- FaFile(ref_path)

get_cpg_counts <- function(bed_path, fa_file) {
  # 1. Load BED file
  # Note: BED is 0-indexed, GenomicRanges is 1-indexed. 
  # read_tsv handles the shift if we specify col_types.
  tiles_df <- read_tsv(bed_path, 
                       col_names = c("chrom", "start", "end"), 
                       col_types = "cii",
                       comment = "#")
  
  # 2. Convert to GRanges
  # We add 1 to start because BED is 0-based [start, end)
  tiles_gr <- GRanges(
    seqnames = tiles_df$chrom,
    ranges = IRanges(start = tiles_df$start + 1, end = tiles_df$end)
  )
  
  # 3. Extract sequences from the FASTA
  # This only pulls the sequences needed for the tiles
  tile_seqs <- getSeq(fa_file, tiles_gr)
  
  # 4. Count CpGs (dinucleotide CG)
  tiles_df$cpg_count <- vcountPattern("CG", tile_seqs)
  
  return(tiles_df)
}


# Process tiles
res_100kb <- get_cpg_counts(tiles_100kb_path, fa)
res_10kb  <- get_cpg_counts(tiles_10kb_path, fa)

# Combine for easy comparison
all_stats <- bind_rows(
  res_100kb %>% mutate(resolution = "100kb"),
  res_10kb %>% mutate(resolution = "10kb")
)

# Calculate Summary Statistics
summary_table <- all_stats %>%
  group_by(resolution) %>%
  summarise(
    mean_cpg   = mean(cpg_count),
    median_cpg = median(cpg_count),
    sd_cpg     = sd(cpg_count),
    min_cpg    = min(cpg_count),
    max_cpg    = max(cpg_count),
    total_tiles = n()
  )

print(summary_table)

all_stats_nonzero <- all_stats |> 
  filter(cpg_count > 0) |> 
  mutate(resolution = factor(resolution, levels = c("10kb", "100kb")))


CpG_counts <- ggplot(all_stats_nonzero, aes(x = cpg_count, fill = resolution)) +
  geom_density(alpha = 0.6, color = NA) +
  facet_wrap(~resolution, scales = "free") +
  scale_x_log10() +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title = "",
    x = "CpG Count (log10 scale)",
    y = "Density",
    fill = NULL
  ) +
  theme_minimal(base_size = 16) +
  theme(
    legend.position = "none",
    
    # Larger, clearer facet labels
    strip.text = element_text(size = 16, face = "bold"),
    
    # Axis titles and tick labels
    axis.title = element_text(size = 16, face = "bold"),
    axis.text = element_text(size = 13),
    
    # Centered title
    plot.title = element_text(
      size = 18,
      face = "bold",
      hjust = 0.5
    ),
    
    # Cleaner panel spacing
    panel.spacing = unit(1, "lines")
  )

print(CpG_counts)

ggsave("res/Figure_cpg_density_plot.png", plot = CpG_counts,  width = 10, height = 6, dpi = 300)
