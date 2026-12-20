#!/usr/bin/env Rscript
# Comprehensive sample-level sensitivity battery (R1 #1, Editor #4).
# Per habitat, four model variants for the 10/50 ratio:
#  (a) plain sample-level GAM; (b) study-balanced weights; (c) grid-balanced weights;
#  (d) sample-level GAM + Project random intercept.
# Plus Mundlak within/between decomposition for key habitats.
suppressMessages(library(mgcv)); suppressMessages(library(MASS))
d <- read.csv('/mnt/shared-workspace/shared/sample_level_base.csv')
d <- d[!is.na(d$rich90) & d$rich90 > 0 & !is.na(d$Project) & d$Project != '', ]
d$log_rich <- log(d$rich90); d$log_reads <- log(d$n_reads)
d$lat_abs <- abs(d$lat); d$Project <- factor(d$Project); d$Technology <- factor(d$Technology)

ratio10_50 <- function(g, x, latvar='lat_abs', exclude=NULL) {
  nd <- data.frame(lat_abs=c(10,50), lat_within=c(10,50)-median(x$lat_abs),
                   lat_between=rep(median(x$lat_abs),2),
                   log_reads=median(x$log_reads),
                   Technology=factor(names(which.max(table(x$Technology))), levels=levels(x$Technology)),
                   Project=factor(levels(x$Project)[1], levels=levels(x$Project)))
  args <- list(object=g, newdata=nd, type='lpmatrix', newdata.guaranteed=TRUE)
  if (!is.null(exclude)) args$exclude <- exclude
  Xp <- tryCatch(do.call(predict, args), error=function(e) NULL)
  if (is.null(Xp)) return(rep(NA_real_, 3))
  sims <- mvrnorm(2000, coef(g), vcov(g)) %*% (Xp[1,] - Xp[2,])
  round(exp(quantile(sims, c(.5,.025,.975), na.rm=TRUE)), 3)
}
fmt <- function(v) if (any(is.na(v))) 'NA' else sprintf('%.3f (%.3f-%.3f)', v[1], v[2], v[3])

HAB <- c('soil_natural','soil_agricultural','freshwater','marine_planktonic','marine_sediment',
         'wastewater','urban_built','plant_rhizosphere','plant_phyllosphere','human_gut',
         'animal_gut','animal_skin')
res <- list()
for (hab in HAB) {
  x <- d[d$habitat == hab, ]; x$Project <- factor(droplevels(x$Project))
  if (nrow(x) < 1000 || nlevels(x$Project) < 10) next
  x$glat <- floor(x$lat); x$glon <- floor(x$lon)
  cell <- paste(x$glat, x$glon)
  w_study <- 1 / as.numeric(table(x$Project)[as.character(x$Project)])
  w_cell  <- 1 / as.numeric(table(cell)[cell])
  f <- log_rich ~ s(lat_abs, bs='tp', k=8) + s(log_reads, bs='tp', k=4) + Technology
  ga <- tryCatch(gam(f, data=x, method='REML'), error=function(e) NULL)
  gb <- tryCatch(gam(f, data=x, weights=w_study, method='REML'), error=function(e) NULL)
  gc <- tryCatch(gam(f, data=x, weights=w_cell, method='REML'), error=function(e) NULL)
  gd <- tryCatch(gam(update(f, . ~ . + s(Project, bs='re')), data=x, method='REML'),
                 error=function(e) NULL)
  ra <- if (is.null(ga)) rep(NA_real_,3) else ratio10_50(ga, x)
  rb <- if (is.null(gb)) rep(NA_real_,3) else ratio10_50(gb, x)
  rc <- if (is.null(gc)) rep(NA_real_,3) else ratio10_50(gc, x)
  rd <- if (is.null(gd)) rep(NA_real_,3) else ratio10_50(gd, x, exclude='s(Project)')
  span <- tapply(x$lat_abs, x$Project, function(v) diff(range(v)))
  res[[hab]] <- data.frame(habitat=hab, n_samples=nrow(x), n_studies=nlevels(x$Project),
    median_study_latspan=round(median(span),1), plain=fmt(ra), study_balanced=fmt(rb),
    grid_balanced=fmt(rc), with_project_RE=fmt(rd))
  cat(hab, '| plain', fmt(ra), '| study-bal', fmt(rb), '| grid-bal', fmt(rc), '| +RE', fmt(rd), '\n')
}
resdf <- do.call(rbind, res)
write.csv(resdf, '/mnt/shared-workspace/shared/sample_level_battery.csv', row.names=FALSE)

# Mundlak within/between decomposition for the four habitats with supported gradients + freshwater
cat('\n=== Mundlak decomposition (linear within/between) ===\n')
ml <- list()
for (hab in c('soil_natural','freshwater','marine_planktonic','human_gut','plant_rhizosphere','wastewater')) {
  x <- d[d$habitat == hab, ]; x$Project <- factor(droplevels(x$Project))
  x$lat_within <- x$lat_abs - ave(x$lat_abs, x$Project)
  x$lat_between <- ave(x$lat_abs, x$Project)
  m <- tryCatch(bam(log_rich ~ lat_within + lat_between + s(log_reads, bs='tp', k=4) + Technology +
              s(Project, bs='re'), data=x, method='fREML', discrete=TRUE), error=function(e) NULL)
  if (is.null(m)) next
  cf <- summary(m)$p.table
  ml[[hab]] <- data.frame(habitat=hab,
    b_within=round(cf['lat_within','Estimate'],4), p_within=signif(cf['lat_within','Pr(>|t|)'],3),
    b_between=round(cf['lat_between','Estimate'],4), p_between=signif(cf['lat_between','Pr(>|t|)'],3))
  cat(hab, '| within:', round(cf['lat_within','Estimate'],4), 'P=', signif(cf['lat_within','Pr(>|t|)'],3),
      '| between:', round(cf['lat_between','Estimate'],4), 'P=', signif(cf['lat_between','Pr(>|t|)'],3), '\n')
}
write.csv(do.call(rbind, ml), '/mnt/shared-workspace/shared/mundlak_decomposition.csv', row.names=FALSE)
cat('BATTERY_DONE\n')
