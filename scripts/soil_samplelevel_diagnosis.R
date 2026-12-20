#!/usr/bin/env Rscript
# Diagnose sample-level vs grid-level direction discrepancy for natural soils.
suppressMessages(library(mgcv)); suppressMessages(MASS <- library(MASS))
d <- read.csv('/mnt/shared-workspace/shared/sample_level_base.csv')
d <- d[!is.na(d$rich90) & d$rich90 > 0 & !is.na(d$Project) & d$Project != '', ]
d$log_rich <- log(d$rich90); d$log_reads <- log(d$n_reads)
d$lat_abs <- abs(d$lat); d$Project <- factor(d$Project); d$Technology <- factor(d$Technology)
x <- d[d$habitat == 'soil_natural', ]; x$Project <- factor(droplevels(x$Project))
cat('soil_natural samples:', nrow(x), 'studies:', nlevels(x$Project), '\n')

ratio10_50 <- function(g, x, exclude=NULL) {
  nd <- data.frame(lat_abs=c(10,50), log_reads=median(x$log_reads),
                   Technology=factor('AMPLICON', levels=levels(x$Technology)),
                   Project=factor(levels(x$Project)[1], levels=levels(x$Project)))
  args <- list(object=g, newdata=nd, type='lpmatrix', newdata.guaranteed=TRUE)
  if (!is.null(exclude)) args$exclude <- exclude
  Xp <- do.call(predict, args)
  sims <- mvrnorm(2000, coef(g), vcov(g)) %*% (Xp[1,]-Xp[2,])
  round(exp(quantile(sims, c(.5,.025,.975))), 3)
}

# (a) plain sample-level GAM (no Project RE)
ga <- gam(log_rich ~ s(lat_abs, bs='tp', k=8) + s(log_reads, bs='tp', k=4) + Technology,
          data=x, method='REML')
cat('(a) sample-level plain GAM ratio:', ratio10_50(ga, x), '\n')

# (b) study-balanced weights: each study total weight 1
w <- 1 / as.numeric(table(x$Project)[as.character(x$Project)])
gb <- gam(log_rich ~ s(lat_abs, bs='tp', k=8) + s(log_reads, bs='tp', k=4) + Technology,
          data=x, weights=w, method='REML')
cat('(b) study-balanced sample GAM ratio:', ratio10_50(gb, x), '\n')

# (c) grid-balanced weights: each 1-deg cell total weight 1
x$glat <- floor(x$lat); x$glon <- floor(x$lon)
cell <- paste(x$glat, x$glon)
wc <- 1 / as.numeric(table(cell)[cell])
gc <- gam(log_rich ~ s(lat_abs, bs='tp', k=8) + s(log_reads, bs='tp', k=4) + Technology,
          data=x, weights=wc, method='REML')
cat('(c) grid-balanced sample GAM ratio:', ratio10_50(gc, x), '\n')

# (d) with Project RE (as before, for the record)
gd <- gam(log_rich ~ s(lat_abs, bs='tp', k=8) + s(log_reads, bs='tp', k=4) + Technology +
          s(Project, bs='re'), data=x, method='REML')
cat('(d) sample GAM + Project RE ratio:', ratio10_50(gd, x, exclude='s(Project)'), '\n')

# (e) top studies table
top <- as.data.frame(sort(table(x$Project), decreasing=TRUE)[1:12])
names(top) <- c('Project','n')
top$median_lat_abs <- sapply(top$Project, function(p) round(median(x$lat_abs[x$Project==p]),1))
top$median_rich90 <- sapply(top$Project, function(p) round(median(x$rich90[x$Project==p]),1))
top$lat_range <- sapply(top$Project, function(p) paste(round(range(x$lat_abs[x$Project==p]),0), collapse='-'))
print(top)

# (f) mean richness by 10-deg band: raw sample-level vs study-balanced vs grid-level
x$band <- floor(x$lat_abs/10)*10
agg_raw <- aggregate(rich90 ~ band, x, median)
agg_bal <- aggregate(rich90 ~ band, x, function(v) median(v))  # placeholder
cellmed <- aggregate(rich90 ~ band + glat + glon, x, median)
agg_grid <- aggregate(rich90 ~ band, cellmed, median)
print(data.frame(band=agg_raw$band, sample_median=round(agg_raw$rich90,1),
                 grid_median=round(agg_grid$rich90,1)))
cat('DIAG_DONE\n')
