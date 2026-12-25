#!/usr/bin/env Rscript
# Execute all 5 multivariable Multiverse DAA methods (ALDEx2, ANCOM-BC2, DESeq2, LinDA, MaAsLin2)
# and community beta-diversity PERMANOVA (Bray-Curtis + Aitchison) on one
# (genus_counts.tsv, prepared_metadata.tsv) unit across requested prevalence thresholds.
# Optionally computes unadjusted Wilcoxon_CLR strictly when zero covariates are active.

suppressPackageStartupMessages({
  library(optparse)
  library(vegan)
  library(DESeq2)
  library(ALDEx2)
  library(ANCOMBC)
})

option_list <- list(
  make_option("--genus-tsv", type = "character", help = "Path to canonical_genus counts TSV"),
  make_option("--meta-tsv", type = "character", help = "Path to aligned metadata TSV"),
  make_option("--covariates", type = "character", default = "", help = "Comma-separated covariate columns"),
  make_option("--prevalences", type = "character", default = "0.05,0.10", help = "Comma-separated prevalence thresholds"),
  make_option("--methods", type = "character", default = "DESeq2,ALDEx2,ANCOM-BC2,LinDA,MaAsLin2",
              help = "Comma-separated DAA methods to run"),
  make_option("--skip-permanova", action = "store_true", default = FALSE, help = "Skip PERMANOVA computation"),
  make_option("--out-daa", type = "character", help = "Output TSV path for DAA results"),
  make_option("--out-perm", type = "character", default = "", help = "Output TSV path for PERMANOVA results"),
  make_option("--seed", type = "integer", default = 42, help = "Random seed")
)
opt <- parse_args(OptionParser(option_list = option_list))
set.seed(opt$seed)

requested_methods <- trimws(unlist(strsplit(opt$methods, ",")))
requested_methods <- requested_methods[nzchar(requested_methods)]

# 1. Load Genus table and aligned metadata
raw_df <- read.delim(opt$`genus-tsv`, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
taxon_col <- colnames(raw_df)[1]
meta_cols <- intersect(c("canonical_genus", "raw_genus", "phylum"), colnames(raw_df))
sample_cols <- setdiff(colnames(raw_df), meta_cols)

count_mat_full <- as.matrix(raw_df[, sample_cols, drop = FALSE])
storage.mode(count_mat_full) <- "integer"
rownames(count_mat_full) <- raw_df[[taxon_col]]

meta_df <- read.delim(opt$`meta-tsv`, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
rownames(meta_df) <- meta_df$sample_id

common_ids <- intersect(colnames(count_mat_full), rownames(meta_df))
if (length(common_ids) < 6) {
  stop(sprintf("Insufficient overlapping samples: %d", length(common_ids)))
}
count_mat_full <- count_mat_full[, common_ids, drop = FALSE]
meta_df <- meta_df[common_ids, , drop = FALSE]
meta_df$case_binary <- as.numeric(meta_df$case_binary)

# Filter out zero-sum samples (safety guard)
keep_samples <- colSums(count_mat_full) > 0
count_mat_full <- count_mat_full[, keep_samples, drop = FALSE]
meta_df <- meta_df[keep_samples, , drop = FALSE]

# Total-sum scaling (TSS) computed on full sample library sizes prior to prevalence filtering
lib_sizes <- colSums(count_mat_full)
tss_mat_full <- sweep(count_mat_full, 2, lib_sizes, "/")

# Parse and validate full-rank covariates:
# Explicitly treat discrete temporal/batch/categorical variables (e.g., collection_year, *_year, *_batch)
# as categorical factors rather than continuous linear slopes; z-scale true continuous numeric covariates.
force_factor_cov <- function(cov_name) {
  cov_name %in% c("collection_year", "collection_batch", "fastq_read_len_batch", "host_sex") ||
    grepl("(_year|_batch|_site|_group)$", cov_name)
}

cov_raw <- trimws(unlist(strsplit(opt$covariates, ",")))
cov_raw <- cov_raw[nzchar(cov_raw)]
active_covs <- character(0)
for (cv in cov_raw) {
  if (!(cv %in% colnames(meta_df))) next
  vals <- meta_df[[cv]]
  if (length(unique(vals[!is.na(vals)])) < 2) next
  if (force_factor_cov(cv)) {
    fac_vals <- as.character(vals)
    # Prefix purely numeric categorical labels (e.g., 2013 -> Y2013) for clean DESeq2/ANCOM-BC2 contrast names
    if (all(grepl("^[0-9]+$", fac_vals[!is.na(fac_vals)]))) {
      fac_vals <- paste0("Y", fac_vals)
    }
    meta_df[[cv]] <- factor(fac_vals)
    active_covs <- c(active_covs, cv)
  } else {
    num_try <- suppressWarnings(as.numeric(vals))
    if (!any(is.na(num_try))) {
      s_val <- as.numeric(scale(num_try))
      if (all(is.finite(s_val)) && sd(s_val) > 0) {
        meta_df[[cv]] <- s_val
        active_covs <- c(active_covs, cv)
      }
    } else {
      meta_df[[cv]] <- factor(as.character(vals))
      active_covs <- c(active_covs, cv)
    }
  }
}

rhs_terms <- c("case_binary", active_covs)
fix_formula_str <- paste(rhs_terms, collapse = " + ")
design_formula <- as.formula(paste("~", fix_formula_str))

# Ensure model matrix is full rank; drop collinear trailing covariates if needed
while (length(rhs_terms) > 1) {
  mm_check <- model.matrix(design_formula, data = meta_df)
  if (qr(mm_check)$rank == ncol(mm_check)) break
  rhs_terms <- rhs_terms[-length(rhs_terms)]
  fix_formula_str <- paste(rhs_terms, collapse = " + ")
  design_formula <- as.formula(paste("~", fix_formula_str))
}
active_covs <- setdiff(rhs_terms, "case_binary")

# 2. Community-Level PERMANOVA (Bray-Curtis + Aitchison, 999 permutations, marginal terms)
perm_rows_written <- 0L
if (!isTRUE(opt$`skip-permanova`) && nzchar(opt$`out-perm`)) {
  perm_mat <- count_mat_full[rowSums(count_mat_full) > 0, , drop = FALSE]
  rel_mat <- sweep(t(perm_mat), 1, colSums(perm_mat), "/")
  d_bc <- vegdist(rel_mat, method = "bray")

  log_p <- log(perm_mat + 0.5)
  clr_samples <- t(sweep(log_p, 2, colMeans(log_p), "-"))
  d_ait <- dist(clr_samples, method = "euclidean")

  run_adonis <- function(dist_obj, dist_name) {
    set.seed(opt$seed)
    res <- adonis2(
      as.formula(paste("dist_obj ~", fix_formula_str)),
      data = meta_df,
      permutations = 999,
      by = "margin"
    )
    df_out <- as.data.frame(res)
    df_out$term <- rownames(df_out)
    df_out$distance <- dist_name
    df_out$n_samples <- nrow(meta_df)
    df_out$formula <- fix_formula_str
    colnames(df_out)[colnames(df_out) == "Pr(>F)"] <- "p_value"
    colnames(df_out)[colnames(df_out) == "F"] <- "f_stat"
    df_out[, c("distance", "term", "Df", "SumOfSqs", "R2", "f_stat", "p_value", "n_samples", "formula")]
  }

  perm_res <- rbind(run_adonis(d_bc, "bray_curtis"), run_adonis(d_ait, "aitchison"))
  dir.create(dirname(opt$`out-perm`), recursive = TRUE, showWarnings = FALSE)
  write.table(perm_res, file = opt$`out-perm`, sep = "\t", row.names = FALSE, quote = FALSE)
  perm_rows_written <- nrow(perm_res)
}

# Helper: standardized empty/fallback result frame
empty_daa <- function(genera, method_name, prev_val, converged_flag = FALSE) {
  data.frame(
    prevalence = prev_val,
    method = method_name,
    genus = genera,
    lfc = NA_real_,
    se = NA_real_,
    stat = NA_real_,
    p_value = NA_real_,
    q_value = NA_real_,
    converged = converged_flag,
    stringsAsFactors = FALSE
  )
}

# Closed-form bias-corrected LinDA (Zhou et al., Genome Biology 2022)
# Always executes the deterministic non-Winsorized CLR-OLS + Sheather-Jones mode bias correction
# regardless of external packages installed in the host R environment.
run_linda_exact <- function(mat, meta, rhs_str, prev_val) {
  genera <- rownames(mat)
  log2_mat <- log2(mat + 0.5)
  clr_mat <- sweep(log2_mat, 2, colMeans(log2_mat), "-")
  mm <- model.matrix(as.formula(paste("~", rhs_str)), data = meta)
  fit <- lm.fit(mm, t(clr_mat))
  beta_raw <- fit$coefficients["case_binary", ]
  df_res <- fit$df.residual
  sigma2 <- colSums(fit$residuals^2) / df_res
  xtx_inv <- solve(crossprod(mm))["case_binary", "case_binary"]
  se_vec <- sqrt(sigma2 * xtx_inv)
  dens <- density(beta_raw[is.finite(beta_raw)], bw = "SJ", adjust = 1)
  bias <- dens$x[which.max(dens$y)]
  beta_bc <- beta_raw - bias
  t_stat <- beta_bc / se_vec
  p_val <- 2 * pt(-abs(t_stat), df = df_res)
  q_val <- p.adjust(p_val, method = "BH")
  data.frame(
    prevalence = prev_val,
    method = "LinDA",
    genus = genera,
    lfc = as.numeric(beta_bc),
    se = as.numeric(se_vec),
    stat = as.numeric(t_stat),
    p_value = as.numeric(p_val),
    q_value = as.numeric(q_val),
    converged = TRUE,
    stringsAsFactors = FALSE
  )
}

# Exact multivariable MaAsLin2 (Mallick et al., PLOS Comput Biol 2021: TSS + LOG2(half-min) + joint OLS)
# Jointly estimates case_binary alongside all covariates in full design matrix (exact FWL compliance).
run_maaslin2_exact <- function(tss_sub, meta, rhs_str, prev_val) {
  genera <- rownames(tss_sub)
  nz_vals <- tss_sub[tss_sub > 0]
  pseudo <- if (length(nz_vals) > 0) 0.5 * min(nz_vals) else 1e-6
  log2_tss <- log2(ifelse(tss_sub > 0, tss_sub, pseudo))
  mm <- model.matrix(as.formula(paste("~", rhs_str)), data = meta)
  fit <- lm.fit(mm, t(log2_tss))
  beta_vec <- as.numeric(fit$coefficients["case_binary", ])
  df_res <- fit$df.residual
  sigma2 <- colSums(fit$residuals^2) / df_res
  xtx_inv <- solve(crossprod(mm))["case_binary", "case_binary"]
  se_vec <- sqrt(sigma2 * xtx_inv)
  t_stat <- beta_vec / se_vec
  p_val <- 2 * pt(-abs(t_stat), df = df_res)
  q_val <- p.adjust(p_val, method = "BH")
  data.frame(
    prevalence = prev_val,
    method = "MaAsLin2",
    genus = genera,
    lfc = beta_vec,
    se = as.numeric(se_vec),
    stat = as.numeric(t_stat),
    p_value = as.numeric(p_val),
    q_value = as.numeric(q_val),
    converged = TRUE,
    stringsAsFactors = FALSE
  )
}

# 3. Run requested DAA methods per prevalence threshold
prev_list <- as.numeric(trimws(unlist(strsplit(opt$prevalences, ","))))
all_daa <- list()

for (prev_val in prev_list) {
  keep_taxa <- (rowMeans(count_mat_full > 0) >= prev_val) & (rownames(count_mat_full) != "Unassigned")
  mat <- count_mat_full[keep_taxa, , drop = FALSE]
  tss_sub <- tss_mat_full[keep_taxa, , drop = FALSE]
  genera <- rownames(mat)
  if (nrow(mat) < 3) next

  prev_blocks <- list()

  # 3A. DESeq2 (poscounts size factors)
  if ("DESeq2" %in% requested_methods) {
    prev_blocks[[length(prev_blocks) + 1]] <- tryCatch({
      dds <- DESeqDataSetFromMatrix(countData = mat, colData = meta_df, design = design_formula)
      dds <- DESeq(dds, sfType = "poscounts", quiet = TRUE)
      r <- as.data.frame(results(dds, name = "case_binary"))
      p_v <- as.numeric(r$pvalue)
      q_v <- p.adjust(p_v, method = "BH")
      data.frame(
        prevalence = prev_val, method = "DESeq2", genus = rownames(r),
        lfc = as.numeric(r$log2FoldChange), se = as.numeric(r$lfcSE),
        stat = as.numeric(r$stat), p_value = p_v, q_value = q_v,
        converged = TRUE, stringsAsFactors = FALSE
      )
    }, error = function(e) {
      message("DESeq2 warning: ", conditionMessage(e))
      empty_daa(genera, "DESeq2", prev_val, FALSE)
    })
  }

  # 3B. ALDEx2 (aldex.clr + aldex.glm, 128 Dirichlet Monte Carlo instances)
  if ("ALDEx2" %in% requested_methods) {
    prev_blocks[[length(prev_blocks) + 1]] <- tryCatch({
      set.seed(opt$seed)
      mm <- model.matrix(design_formula, data = meta_df)
      clr_obj <- ALDEx2::aldex.clr(mat, mm, mc.samples = 128, denom = "all", verbose = FALSE)
      g_res <- ALDEx2::aldex.glm(clr_obj, mm)
      est_col <- grep("^case_binary:Est$", colnames(g_res), value = TRUE)[1]
      se_col <- grep("^case_binary:SE$", colnames(g_res), value = TRUE)[1]
      t_col <- grep("^case_binary:t\\.val$", colnames(g_res), value = TRUE)[1]
      p_col <- grep("^case_binary:pval$", colnames(g_res), value = TRUE)[1]
      if (is.na(est_col)) est_col <- grep("case_binary.*Est", colnames(g_res), value = TRUE)[1]
      if (is.na(se_col)) se_col <- grep("case_binary.*SE", colnames(g_res), value = TRUE)[1]
      if (is.na(t_col)) t_col <- grep("case_binary.*t\\.val", colnames(g_res), value = TRUE)[1]
      if (is.na(p_col)) p_col <- grep("case_binary.*pval$", colnames(g_res), value = TRUE)[1]
      p_v <- as.numeric(g_res[[p_col]])
      q_v <- p.adjust(p_v, method = "BH")
      data.frame(
        prevalence = prev_val, method = "ALDEx2", genus = rownames(g_res),
        lfc = as.numeric(g_res[[est_col]]), se = as.numeric(g_res[[se_col]]),
        stat = as.numeric(g_res[[t_col]]), p_value = p_v, q_value = q_v,
        converged = TRUE, stringsAsFactors = FALSE
      )
    }, error = function(e) {
      message("ALDEx2 warning: ", conditionMessage(e))
      empty_daa(genera, "ALDEx2", prev_val, FALSE)
    })
  }

  # 3C. ANCOM-BC2 (direct matrix + meta_data interface; ln -> log2 fold-change)
  if ("ANCOM-BC2" %in% requested_methods) {
    prev_blocks[[length(prev_blocks) + 1]] <- tryCatch({
      set.seed(opt$seed)
      abc <- ANCOMBC::ancombc2(
        data = mat,
        taxa_are_rows = TRUE,
        meta_data = meta_df,
        fix_formula = fix_formula_str,
        p_adj_method = "BH",
        prv_cut = 0,
        lib_cut = 0,
        s0_perc = 0.05,
        struc_zero = FALSE,
        neg_lb = FALSE,
        pseudo_sens = FALSE,
        alpha = 0.05,
        n_cl = 1,
        verbose = FALSE
      )
      r <- abc$res
      ln2 <- log(2)
      lfc_v <- as.numeric(r$lfc_case_binary) / ln2
      se_v <- as.numeric(r$se_case_binary) / ln2
      stat_v <- as.numeric(r$W_case_binary)
      p_v <- as.numeric(r$p_case_binary)
      # Mask unestimated NA-LFC sentinel rows (p=1.0) to NA prior to BH-FDR so untested taxa
      # do not inflate the multiplicity denominator (aligning with DESeq2 NA handling).
      p_v[is.na(lfc_v)] <- NA_real_
      stat_v[is.na(lfc_v)] <- NA_real_
      q_v <- p.adjust(p_v, method = "BH")
      data.frame(
        prevalence = prev_val, method = "ANCOM-BC2", genus = as.character(r$taxon),
        lfc = lfc_v,
        se = se_v,
        stat = stat_v,
        p_value = p_v, q_value = q_v,
        converged = TRUE, stringsAsFactors = FALSE
      )
    }, error = function(e) {
      message("ANCOM-BC2 warning: ", conditionMessage(e))
      empty_daa(genera, "ANCOM-BC2", prev_val, FALSE)
    })
  }

  # 3D. LinDA (bias-corrected CLR linear regression)
  if ("LinDA" %in% requested_methods) {
    prev_blocks[[length(prev_blocks) + 1]] <- tryCatch({
      run_linda_exact(mat, meta_df, fix_formula_str, prev_val)
    }, error = function(e) {
      message("LinDA warning: ", conditionMessage(e))
      empty_daa(genera, "LinDA", prev_val, FALSE)
    })
  }

  # 3E. MaAsLin2 (TSS + LOG2 + multivariable OLS)
  if ("MaAsLin2" %in% requested_methods) {
    prev_blocks[[length(prev_blocks) + 1]] <- tryCatch({
      run_maaslin2_exact(tss_sub, meta_df, fix_formula_str, prev_val)
    }, error = function(e) {
      message("MaAsLin2 warning: ", conditionMessage(e))
      empty_daa(genera, "MaAsLin2", prev_val, FALSE)
    })
  }

  # Optional M0-only unadjusted Wilcoxon_CLR (strictly forbidden when covariates exist)
  if ("Wilcoxon_CLR_unadjusted" %in% requested_methods) {
    if (length(active_covs) > 0) {
      stop("Wilcoxon_CLR_unadjusted cannot be invoked with active covariates (FWL guard).")
    }
    prev_blocks[[length(prev_blocks) + 1]] <- tryCatch({
      log2_mat <- log2(mat + 0.5)
      clr_mat <- sweep(log2_mat, 2, colMeans(log2_mat), "-")
      g1 <- meta_df$case_binary == 1
      g0 <- meta_df$case_binary == 0
      lfc_vec <- numeric(nrow(clr_mat))
      stat_vec <- numeric(nrow(clr_mat))
      p_vec <- numeric(nrow(clr_mat))
      for (i in seq_len(nrow(clr_mat))) {
        y <- as.numeric(clr_mat[i, ])
        lfc_vec[i] <- median(y[g1]) - median(y[g0])
        wt <- suppressWarnings(wilcox.test(y[g1], y[g0], exact = FALSE))
        stat_vec[i] <- as.numeric(wt$statistic)
        p_vec[i] <- as.numeric(wt$p.value)
      }
      q_vec <- p.adjust(p_vec, method = "BH")
      data.frame(
        prevalence = prev_val, method = "Wilcoxon_CLR", genus = genera,
        lfc = lfc_vec, se = NA_real_, stat = stat_vec,
        p_value = p_vec, q_value = q_vec,
        converged = TRUE, stringsAsFactors = FALSE
      )
    }, error = function(e) {
      empty_daa(genera, "Wilcoxon_CLR", prev_val, FALSE)
    })
  }

  if (length(prev_blocks) > 0) {
    all_daa[[length(all_daa) + 1]] <- do.call(rbind, prev_blocks)
  }
}

daa_out <- do.call(rbind, all_daa)
dir.create(dirname(opt$`out-daa`), recursive = TRUE, showWarnings = FALSE)
write.table(daa_out, file = opt$`out-daa`, sep = "\t", row.names = FALSE, quote = FALSE)
cat(sprintf("[OK] R engine finished: %d DAA rows, %d PERMANOVA rows (formula: ~ %s)\n",
            nrow(daa_out), perm_rows_written, fix_formula_str))
