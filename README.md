# codaviz <img src="man/figures/logo.svg" align="right" height="139" alt="codaviz hex logo" />

`codaviz` is an R package for exploratory visualisation of compositional data, with a focus on longitudinal microbiome sequencing studies. All plotting functions return extensible `ggplot2` objects covering the three core domains of longitudinal microbiome exploratory analysis: individual taxonomic composition over time,  within-sample diversity over time, and between-sample diversity & ordination over time.

## Installation

```r
# Install from GitHub
pak::pak("luhann/codaviz")
```

## Quick Start

```r
library("codaviz")

# Suppose `df` is a longitudinal table with participant IDs, visit numbers, and ASV counts:
# 1. Individual relative abundance barplots (aggregating to top 15 taxa + "Other")
individual_abundance_plot(df, id = "pid", timepoint = "visit", subset = 1:8, top_taxa = 15)

# 2. Longitudinal radial iris plots
iris_plot(df, id = "pid", timepoint = "visit", subset = 1:8, ncol = 4, top_taxa = 15)

# 3. Longitudinal Shannon diversity trajectories with group mean overlays
diversity_plot(df, id = "pid", timepoint = "visit", colour = "group", summary = TRUE)

# 4. Hill diversity curves D(q) across orders q in [0, 2]
diversity_curve_plot(df, id = "pid", timepoint = "visit", subset = 1:8)

# 5. Longitudinal robust Aitchison PCA biplot (facetted or connected trajectories)
comp_biplot(df, id = "pid", timepoint = "visit", type = "facet", colour = "group", top_loadings = 10)
comp_biplot(df, id = "pid", timepoint = "visit", type = "trajectory", colour = "group", summary = TRUE)

# Or run robust Aitchison PCA directly on a count matrix and call base biplot()
fit = rpca(asv_matrix, method = "rclr", rank = 3)
biplot(fit, top_loadings = 10)
```

## Working with `phyloseq` and Interactive Plots

All plotting functions accept `phyloseq` objects directly, or you can aggregate to any taxonomic rank via `from_phyloseq()`:

```r
genus_dt = from_phyloseq(ps, meta_cols = c("pid", "visit", "group"), tax_rank = "Genus")
comp_biplot(genus_dt, id = "pid", timepoint = "visit", colour = "group")
```

Because every `codaviz` plot is a standard `ggplot2` object, interactive plots with hover tooltips can be created directly with `plotly`:

```r
p = comp_biplot(df, id = "pid", timepoint = "visit", colour = "group", repel = FALSE)
plotly::ggplotly(p)
```

## License

MIT © Luke Hannan
