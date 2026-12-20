#!/usr/bin/env Rscript
# Sample-level mixed model sensitivity (R1 #1, Editor #4):
# log(rich90) ~ s(|lat|) + s(log reads) + Technology + (1|Project) per habitat.
# bam with discrete=TRUE for large habitats. Ratio 10/50 with posterior-simulation CI.
suppressMessages(library(mgcv)); suppressMessages(library(MASS))
if (TRUE) {
  # fallback: read parquet via reticulate-free route -> use fst-like csv dump
  csv <- '/mnt/shared-workspace/shared/sample_level_base.csv'
  d <- read.csv(csv)
} else {
  d <- arrow::read_parquet('/mnt/shared-workspace/shared/sample_level_base.parquet')
}
d <- d[!is.na(d$rich90) & d$rich90 > 0 & !is.na(d$Project) & d$Project != '', ]
d$log_rich <- log(d$rich90); d$log_reads <- log(d$n_reads)
d$lat_abs <- abs(d$lat); d$Project <- factor(d$Project)
d$Technology <- factor(d$Technology)

ratio10_50 <- function(g, d, nsim=2000) {
  nd <- data.frame(lat_abs=c(10,50), log_reads=median(d$log_reads),
                   Technology=factor(names(which.max(table(d$Technology))), levels=levels(d$Technology)),
                   Project=factor(names(which.max(table(d$Project))), levels=levels(d$Project)))
  Xp <- predict(g, newdata=nd, type='lpmatrix', exclude='s(Project)', newdata.guaranteed=TRUE)
  sims <- mvrnorm(nsim, coef(g), vcov(g)) %*% (Xp[1,] - Xp[2,])
  exp(quantile(sims, c(.5,.025,.975)))
}

HAB <- c('soil_natural','soil_agricultural','freshwater','marine_planktonic','marine_sediment',
         'wastewater','urban_built','plant_rhizosphere','plant_phyllosphere','human_gut',
         'animal_gut','animal_skin')
set.seed(21)
out <- list()
for (hab in HAB) {
  x <- d[d$habitat == hab, ]
  if (nrow(x) < 1000 || length(unique(x$Project)) < 10) next
  x$Project <- factor(x$Project)  # drop unused levels
  g <- tryCatch(
    bam(log_rich ~ s(lat_abs, bs='tp', k=8) + s(log_reads, bs='tp', k=4) + Technology +
        s(Project, bs='re'), data=x, method='fREML', discrete=TRUE),
    error=function(e) { cat(hab, 'ERR:', conditionMessage(e), '\n'); NULL })
  if (is.null(g)) next
  r <- ratio10_50(g, x)
  vca <- gam.vcomp(g)$all
  out[[hab]] <- data.frame(habitat=hab, n_samples=nrow(x), n_studies=length(unique(x$Project)),
    ratio=round(r[1],3), lo=round(r[2],3), hi=round(r[3],3),
    dev_expl=round(summary(g)$dev.expl,3),
    study_sd=round(as.numeric(vca[grep('Project', names(vca))][1]),3),
    lat_p=signif(summary(g)$s.table['s(lat_abs)','p-value'],3))
  cat(hab, 'done:', round(r[1],3), '\n')
}
res <- do.call(rbind, out)
write.csv(res, '/mnt/shared-workspace/shared/sample_level_mixed_results.csv', row.names=FALSE)
print(res)
cat('SAMPLE_LEVEL_DONE\n')
