#!/usr/bin/env Rscript
# Summarize successful pairs and parameter rankings using base R.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
script_dir <- dirname(normalizePath(script))
source(file.path(script_dir,"manifest_helpers.R"))
args <- commandArgs(TRUE)
if ("--help" %in% args) {
  cat("Rscript test/stress/analyze.R [--manifest PATH] [--three-way | --four-way]\n",
      "Default manifest: test/stress/manifest.R\n",sep="")
  quit(status=0)
}
cli <- parse_stress_cli(args,script_dir,c("--three-way","--four-way"))
args <- cli$flags
source(cli$manifest)
stress_manifest_defaults()
four_way <- "--four-way" %in% args
if(four_way && "--three-way" %in% args) stop("Select one comparison mode")
validate_stress_report_mode(report_mode,four_way || "--three-way" %in% args)
if(four_way || "--three-way" %in% args) {
  source(file.path(script_dir,"stress_helpers.R"))
  source(file.path(script_dir,"diagnostics.R"))
  source(file.path(script_dir,"three_way_helpers.R"))
  source(file.path(script_dir,"three_way_plots.R"))
  if(four_way) {
    require_that(report_mode=="century" && exists("four_way_experiment"),"Use manifest_four_way.R")
    source(file.path(script_dir,"four_way_helpers.R"))
    source(file.path(script_dir,"four_way_summary.R"))
    three_members <- four_members
    three_way_experiment <- four_way_experiment
  }
  folder <- normalizePath(file.path(century_dir,"stress",three_way_experiment),mustWork=TRUE)
  if (report_mode=="century") {
    source(file.path(script_dir,"century_summary.R"))
    analyze_century(folder)
  } else {
    analyze_three_way(folder)
  }
  quit(status=0)
}
folder <- normalizePath(file.path(century_dir, "stress", experiment))
pairs <- read.csv(file.path(folder, "pair.csv"))
runs <- read.csv(file.path(folder, "runs.csv"))
cat("Execution status by catchment and implementation:\n")
print(with(runs, table(basin, implementation, status)))

paired <- subset(pairs, status == "PAIRED" & time_identical & parameters_identical)
cat(nrow(paired), "verified pairs out of", nrow(pairs), "attempted.\n")
if (!nrow(paired)) quit(status = 1)

pdf(file.path(folder, "diagnostics.pdf"), width = 8, height = 7)
rankings <- list()
for (basin in unique(pairs$basin)) {
  all <- pairs[pairs$basin == basin, ]
  good <- paired[paired$basin == basin, ]
  if (!nrow(good)) next
  use <- is.finite(good$KGE_modern) & is.finite(good$KGE_legacy)
  rank <- good[use, ]
  n <- nrow(rank)
  top_n <- max(1L, ceiling(n * 0.05))
  rho <- if (n > 1) suppressWarnings(cor(rank$KGE_modern, rank$KGE_legacy, method = "spearman")) else NA
  best_m <- if (n) rank$parameter_set[which.max(rank$KGE_modern)] else NA_integer_
  best_l <- if (n) rank$parameter_set[which.max(rank$KGE_legacy)] else NA_integer_
  overlap <- if (n) length(intersect(head(rank$parameter_set[order(-rank$KGE_modern)], top_n),
                                    head(rank$parameter_set[order(-rank$KGE_legacy)], top_n))) / top_n else NA
  rankings[[basin]] <- data.frame(basin = basin, attempted = nrow(all), paired = nrow(good),
                                  finite_KGE = n, spearman = rho, top5_overlap = overlap,
                                  best_modern = best_m, best_legacy = best_l,
                                  median_abs_delta_KGE = if(n) median(abs(rank$delta_KGE)) else NA)
  par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1))
  if (n) {
    lim <- range(c(rank$KGE_modern, rank$KGE_legacy))
    if (diff(lim) == 0) lim <- lim + c(-0.01, 0.01)
    plot(rank$KGE_legacy, rank$KGE_modern, xlim = lim, ylim = lim,
         xlab = "Legacy KGE", ylab = "Modern KGE", main = basin,
         pch = 16, col = "#235B87AA")
    abline(0, 1, lty = 2)
    hist(rank$delta_KGE, main = "Paired KGE differences", xlab = "Modern - legacy", col = "#B0CBDF")
  } else {plot.new(); plot.new()}
  hist(good$q_rmse, main = "Daily routed runoff differences", xlab = "RMSE (mm/day)", col = "#B0CBDF")
  ok <- runs[runs$basin == basin & runs$status == "OK" & is.finite(runs$elapsed_s), ]
  if (nrow(ok)) boxplot(elapsed_s ~ implementation, data = ok, ylab = "Wall time (s)",
                        main = "Execution time") else plot.new()
}
dev.off()
ranking <- do.call(rbind, rankings)
write.csv(ranking, file.path(folder, "rankings.csv"), row.names = FALSE)
print(ranking)
cat("Wrote diagnostics.pdf and rankings.csv in", folder, "\n")


# WB2: rank the genuine conservation discrepancies without screening them
# out using calibration performance. Use only the common physical window
# when comparing implementations, and one available window for band checks.
balance_file <- file.path(folder,"water_balance.csv")
if(file.exists(balance_file)) {
  balance <- read.csv(balance_file,stringsAsFactors=FALSE)
  common <- subset(balance,scope=="common")
  groups <- split(common,list(common$basin,common$implementation,common$component),drop=TRUE)
  if(length(groups)) {
    summary <- do.call(rbind,lapply(groups,function(x) {
      k <- which.max(x$max_abs_residual_mm)
      data.frame(basin=x$basin[1],implementation=x$implementation[1],component=x$component[1],
                 runs=nrow(x),median_signed_mm=median(x$residual_mm),
                 median_absolute_mm=median(x$absolute_residual_mm),
                 p95_max_abs_mm=unname(quantile(x$max_abs_residual_mm,.95)),
                 worst_max_abs_mm=x$max_abs_residual_mm[k],
                 worst_parameter_set=x$parameter_set[k],worst_record=x$worst_record[k],
                 worst_time_days=x$worst_time_days[k])
    }))
    write.csv(summary,file.path(folder,"water_balance_summary.csv"),row.names=FALSE)
    pdf(file.path(folder,"water_balance.pdf"),width=9,height=7)
    for(basin in unique(common$basin)) {
      b <- common[common$basin==basin,]
      par(mfrow=c(2,2),mar=c(4.5,4.5,3,1))
      for(component in c("snow","upper_soil","lower_soil","soil","land","routing","catchment","runoff_assembly")) {
        x <- b[b$component==component,]
        if(!nrow(x)) {plot.new(); next}
        # Asinh keeps sign and zeros visible while handling a wide error range.
        boxplot(asinh(residual_mm)~implementation,data=x,
                main=paste(basin,component),ylab="asinh(signed residual / mm)")
        abline(h=0,lty=2)
      }
    }
    dev.off()
    cat("Wrote water_balance_summary.csv and water_balance.pdf\n")
  }
}
