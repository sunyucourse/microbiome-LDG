#!/usr/bin/env Rscript
# Nonlinear-aware bootstrap indirect effects (Editor #3, R1 #5, R2 #6, R3 #13).
# Per case: total effect (GAM lat smooth), a-path M ~ s(lat), b-path log_rich ~ s(lat) + s(M) + covs.
# Indirect effect on the 10/50 log-richness contrast: g_M(Mhat(10)) - g_M(Mhat(50)).
# Grid bootstrap (B=500, percentile CIs). Also linear a*b product estimator for comparison.
suppressMessages(library(mgcv))
env <- read.csv('/workspace/rev/env_grids.csv')
p06 <- read.csv('/workspace/data/processed/p06_grid_population.csv')

cases <- list()
mp <- env[env$habitat=='marine_planktonic' & !is.na(env$sst), ]
mp$M <- mp$sst; mp$cov_rhs <- 'log_effort + tech_frac_wgs'; cases$marine_SST <- mp
rh <- env[env$habitat=='plant_rhizosphere' & !is.na(env$bio4), ]
rh$M <- rh$bio4; rh$cov_rhs <- 'log_effort + tech_frac_wgs'; cases$rhizosphere_BIO4 <- rh
ww <- env[env$habitat=='wastewater' & !is.na(env$sanit_basic), ]
ww <- merge(ww, p06[p06$habitat=='wastewater', c('grid_id','pop_1deg')], by='grid_id', all.x=TRUE)
ww <- ww[!is.na(ww$pop_1deg), ]; ww$log_pop1deg <- log10(ww$pop_1deg); ww$log_gdp <- log10(ww$gdp_pc)
ww$M <- ww$sanit_basic; ww$cov_rhs <- 'log_pop1deg + log_gdp'; cases$wastewater_sanitation <- ww
sn <- env[env$habitat=='soil_natural' & !is.na(env$soil_ph), ]
sn$M <- sn$soil_ph; sn$cov_rhs <- 'log_effort + tech_frac_wgs'; cases$soil_pH_null <- sn

fit_effects <- function(d) {
  covs <- d$cov_rhs[1]
  m0 <- gam(reformulate(sprintf('s(lat_abs, bs="tp", k=6) + %s', covs), response='log_rich'), data=d, method='REML')
  ma <- gam(M ~ s(lat_abs, bs='tp', k=6), data=d, method='REML')
  mb <- gam(reformulate(sprintf('s(lat_abs, bs="tp", k=6) + s(M, bs="tp", k=6) + %s', covs), response='log_rich'), data=d, method='REML')
  nd <- data.frame(lat_abs=c(10,50))
  for (v in c('log_effort','tech_frac_wgs','log_pop1deg','log_gdp'))
    if (v %in% names(d)) nd[[v]] <- median(d[[v]], na.rm=TRUE)
  TE <- as.numeric(diff(predict(m0, newdata=nd, type='terms')[, 's(lat_abs)']))
  TE <- -TE  # effect at 10 minus 50
  nd$lat_abs <- c(10,50)
  Mh <- predict(ma, newdata=nd)
  ndM <- nd; ndM$M <- Mh
  tm <- predict(mb, newdata=ndM, type='terms')
  IE <- as.numeric(tm[1, 's(M)'] - tm[2, 's(M)'])
  DE <- as.numeric(tm[1, 's(lat_abs)'] - tm[2, 's(lat_abs)'])
  # linear product estimator
  la <- lm(reformulate(sprintf('lat_abs + %s', covs), response='M'), data=d)
  lb <- lm(reformulate(sprintf('lat_abs + M + %s', covs), response='log_rich'), data=d)
  ab <- coef(la)['lat_abs'] * coef(lb)['M'] * (10-50)
  c(TE=TE, IE=IE, DE=DE, ab_lin=ab)
}

B <- 500; set.seed(99)
out <- list()
for (nm in names(cases)) {
  d <- cases[[nm]]
  point <- fit_effects(d)
  boots <- matrix(NA, B, 4); colnames(boots) <- c('TE','IE','DE','ab_lin')
  n <- nrow(d)
  for (b in 1:B) {
    db <- d[sample.int(n, n, replace=TRUE), ]
    boots[b, ] <- tryCatch(fit_effects(db), error=function(e) rep(NA,4))
  }
  ci <- apply(boots, 2, quantile, c(.025,.975), na.rm=TRUE)
  out[[nm]] <- data.frame(case=nm, n=n,
    total_10v50=round(point['TE'],3), indirect=round(point['IE'],3),
    IE_lo=round(ci[1,'IE'],3), IE_hi=round(ci[2,'IE'],3),
    direct=round(point['DE'],3), prop_mediated=round(point['IE']/point['TE'],2),
    lin_ab=round(point['ab_lin'],3), lin_lo=round(ci[1,'ab_lin'],3), lin_hi=round(ci[2,'ab_lin'],3))
  cat(nm, ': IE', round(point['IE'],3), '[', round(ci[1,'IE'],3), ',', round(ci[2,'IE'],3), ']\n')
}
res <- do.call(rbind, out)
write.csv(res, '/workspace/rev/mediation_bootstrap.csv', row.names=FALSE)
cat('MEDBOOT_DONE\n')
