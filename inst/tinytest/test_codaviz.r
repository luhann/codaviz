set.seed(2026)

# clr and rclr =========================================================================================================
x = matrix(c(10, 20, 40, 0, 5, 15, 0, 0, 30), nrow = 3, byrow = TRUE)
colnames(x) = c("ASV1", "ASV2", "ASV3")

# CLR rows sum to zero and are scale-invariant on positive matrices
x_pos = x + 1
c1 = clr(x_pos, pseudocount = 0)
c2 = clr(10 * x_pos, pseudocount = 0)
expect_equal(rowSums(c1), rep(0, 3))
expect_equal(c1, c2)
expect_error(clr(x, pseudocount = 0))
expect_error(clr(c(-1, 2, 3)))

# CLR warns when a count-sized pseudocount is applied to proportion rows with zeros
x_prop = x / rowSums(x)
expect_warning(clr(x_prop, pseudocount = 1))

# Vector inputs preserve names
v_named = c(ASV1 = 10, ASV2 = 20, ASV3 = 40)
expect_equal(names(clr(v_named, pseudocount = 0)), names(v_named))
expect_equal(names(rclr(c(ASV1 = 0, ASV2 = 5, ASV3 = 15))), names(v_named))

# rCLR preserves exact log-ratios of observed positive taxa and leaves zeros as NA
r = rclr(x)
expect_true(is.na(r[2, 1]) && is.na(r[3, 1]) && is.na(r[3, 2]))
expect_equal(unname(r[1, 2] - r[1, 1]), log(20 / 10))
expect_equal(unname(r[2, 3] - r[2, 2]), log(15 / 5))
expect_equal(sum(r[1, ], na.rm = TRUE), 0)
expect_equal(sum(r[2, ], na.rm = TRUE), 0)
expect_equal(unname(r[3, 3]), 0)

# All-zero row in rclr returns NA_real_ (not NaN)
r_zero = rclr(rbind(x, c(0, 0, 0)))
expect_true(all(is.na(r_zero[4, ])) && !any(is.nan(r_zero[4, ])))

# rpca =================================================================================================================
u = matrix(rnorm(30 * 2), nrow = 30, ncol = 2)
v = matrix(rnorm(12 * 2), nrow = 12, ncol = 2)
counts = round(exp(u %*% t(v) + 5))
counts[sample(length(counts), 80)] = 0
colnames(counts) = paste0("ASV", seq_len(ncol(counts)))

fit_rclr = rpca(counts, method = "rclr", rank = 2L)
expect_true(inherits(fit_rclr, "codaviz_rpca"))
expect_equal(dim(fit_rclr$scores)[1], 30L)
expect_equal(nrow(fit_rclr$loadings), 12L)
expect_equal(sum(fit_rclr$explained), 1)
expect_true(fit_rclr$explained[1] + fit_rclr$explained[2] > 0.7)

# Double-centring ensures active compositional loading vectors sum to zero
active_pcs = which(fit_rclr$sdev > 1e-8)
expect_true(all(abs(colSums(fit_rclr$loadings[, active_pcs, drop = FALSE])) < 1e-8))

# Non-convergence emits a warning
expect_warning(rpca(counts, method = "rclr", rank = 2L, max_iter = 1L, tol = 1e-16))

fit_clr = rpca(counts, method = "clr", pseudocount = 1)
expect_equal(sum(fit_clr$explained), 1)
# CLR PCA preserves Aitchison distances between samples
expect_equal(as.vector(dist(fit_clr$scores)), as.vector(dist(clr(counts, pseudocount = 1))))

# All-zero taxa and all-zero samples are dropped cleanly
counts_zero = rbind(cbind(counts, ZeroASV = 0), 0)
fit_drop = rpca(counts_zero, method = "rclr", rank = 2L)
expect_equal(nrow(fit_drop$loadings), 12L)
expect_equal(nrow(fit_drop$scores), 30L)
expect_equal(fit_drop$kept_samples, 1:30)

# double_center ========================================================================================================
m = matrix(rnorm(16), 4, 4)
dc = codaviz:::double_center(m)
expect_equal(rowMeans(dc), rep(0, 4))
expect_equal(colMeans(dc), rep(0, 4))

# Plotting functions ===================================================================================================
taxa_names = colnames(counts)
df = data.frame(
  pid = rep(1:10, times = 3),
  timepoint = rep(1:3, each = 10),
  grp = rep(c("A", "B"), each = 5, times = 3),
  age_days = rep(c(30, 60, 90), each = 10) + rep(1:10, times = 3),
  counts,
  stringsAsFactors = FALSE
)

# Extra non-numeric metadata triggers warning unless taxa is supplied explicitly
expect_warning(individual_abundance_plot(df[, c("pid", "timepoint", "grp", taxa_names)], id = "pid", timepoint = "timepoint", subset = 1:3))
p_abund = individual_abundance_plot(df, id = "pid", timepoint = "timepoint", subset = 1:4, taxa = taxa_names, top_taxa = 5L)
expect_true(inherits(p_abund, "ggplot"))
expect_equal(levels(p_abund$data$taxon)[6], "Other")

# transform = FALSE errors when given raw counts
expect_error(individual_abundance_plot(df, id = "pid", timepoint = "timepoint", transform = FALSE, taxa = taxa_names))

# Iris plot & inner_radius validation
p_iris = iris_plot(df, id = "pid", timepoint = "timepoint", subset = 1:4, taxa = taxa_names, inner_radius = 0.25)
expect_true(inherits(p_iris, "ggplot"))
expect_error(iris_plot(df, id = "pid", timepoint = "timepoint", taxa = taxa_names, inner_radius = 1.2))

# Longitudinal alpha diversity & summary overlays
p_div = diversity_plot(df, id = "pid", timepoint = "timepoint", taxa = taxa_names, colour = "grp", summary = TRUE)
expect_true(inherits(p_div, "ggplot"))
p_div_num = diversity_plot(df, id = "pid", timepoint = "timepoint", taxa = taxa_names, colour = "age_days", summary = TRUE)
expect_true(inherits(p_div_num, "ggplot"))

# Hill diversity curves: continuous numeric q including 0.75 & custom facet variable
p_curve = diversity_curve_plot(df, id = "pid", timepoint = "timepoint", taxa = taxa_names, subset = 1:4)
expect_true(inherits(p_curve, "ggplot"))
expect_true(is.numeric(p_curve$data$q))
expect_true(0.75 %in% p_curve$data$q)

p_curve_grp = diversity_curve_plot(df, id = "pid", timepoint = "timepoint", facet = "grp", colour = "grp", taxa = taxa_names)
expect_true(inherits(p_curve_grp, "ggplot"))

# Compositional biplots & S3 stats::biplot method
p_cs = comp_biplot(df[df$timepoint == 1, ], id = "pid", colour = "grp", top_loadings = 5, taxa = taxa_names)
expect_true(inherits(p_cs, "ggplot"))

p_cs_num = comp_biplot(df[df$timepoint == 1, ], id = "pid", colour = "age_days", top_loadings = 5, taxa = taxa_names, repel = FALSE)
expect_true(inherits(p_cs_num, "ggplot"))

p_facet = comp_biplot(df, id = "pid", timepoint = "timepoint", type = "facet", colour = "grp", top_loadings = 5, taxa = taxa_names)
expect_true(inherits(p_facet, "ggplot"))

p_indep = comp_biplot(df, id = "pid", timepoint = "timepoint", type = "facet", shared_space = FALSE, top_loadings = 5, taxa = taxa_names)
expect_true(inherits(p_indep, "ggplot"))

p_traj = comp_biplot(df, id = "pid", timepoint = "timepoint", type = "trajectory", colour = "grp", summary = TRUE, top_loadings = 5, taxa = taxa_names)
expect_true(inherits(p_traj, "ggplot"))

# All-zero sample row keeps metadata aligned in comp_biplot
df_zero = df
df_zero[1, taxa_names] = 0
p_zero = comp_biplot(df_zero, id = "pid", timepoint = "timepoint", colour = "grp", taxa = taxa_names)
expect_equal(nrow(p_zero$data), nrow(df_zero) - 1L)

# S3 biplot method on codaviz_rpca objects
p_s3 = stats::biplot(fit_rclr, colour = df$grp, top_loadings = 5)
expect_true(inherits(p_s3, "ggplot"))

# Optional phyloseq integration
if (requireNamespace("phyloseq", quietly = TRUE)) {
  otu_ps = phyloseq::otu_table(counts, taxa_are_rows = FALSE)
  rownames(otu_ps) = paste0("S", seq_len(nrow(counts)))
  sam_df = data.frame(
    pid = df$pid,
    timepoint = df$timepoint,
    grp = df$grp,
    row.names = rownames(otu_ps),
    stringsAsFactors = FALSE
  )
  tax_mat = cbind(
    Phylum = rep(c("Firmicutes", "Proteobacteria"), length.out = ncol(counts)),
    Genus = rep(c("Staphylococcus", "Moraxella", "Haemophilus"), length.out = ncol(counts))
  )
  rownames(tax_mat) = colnames(counts)
  ps = phyloseq::phyloseq(otu_ps, phyloseq::sample_data(sam_df), phyloseq::tax_table(tax_mat))

  dt_genus = from_phyloseq(ps, meta_cols = c("pid", "timepoint"), tax_rank = "Genus")
  expect_true(all(c("Staphylococcus", "Moraxella", "Haemophilus") %in% names(dt_genus)))

  p_ps = comp_biplot(ps, id = "pid", timepoint = "timepoint", colour = "grp")
  expect_true(inherits(p_ps, "ggplot"))
}
