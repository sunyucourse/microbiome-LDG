#!/usr/bin/env Rscript
# Clean mediation model-sequence table (Table S11): latitude coefficient before/after
# adding each candidate mediator, mediator effect, VIF; plus wastewater spec variants
# and the soil pH x latitude interaction. All OLS on grid-level log richness.
suppressMessages(library(car))
env <- read.csv('/workspace/rev/env_grids.csv')
p06 <- read.csv('/workspace/data/processed/p06_grid_population.csv')

BASE <- 'log_rich ~ lat_abs + log_effort + tech_frac_wgs'
rows <- list()

vif_of <- function(m) {
  v <- tryCatch(car::vif(m), error=function(e) NULL)
  if (is.null(v)) return(c(NA, NA))
  if (is.matrix(v)) v <- v[, 'GVIF']
  c(max(v, na.rm=TRUE), as.numeric(v['lat_abs']))
}

add <- function(habitat, mediator, rhs_extra, label, transform=NULL, drop_covs=FALSE) {
  d <- env[env$habitat == habitat, ]
  if (!is.null(transform)) d <- transform(d)
  need <- all.vars(as.formula(paste('~', rhs_extra)))
  d <- d[complete.cases(d[, c('log_rich','lat_abs','log_effort','tech_frac_wgs', need), drop=FALSE]), ]
  if (nrow(d) < 30) return(NULL)
  base_rhs <- if (drop_covs) 'log_rich ~ lat_abs' else BASE
  m0 <- lm(as.formula(base_rhs), data=d)
  m1 <- lm(as.formula(paste(base_rhs, '+', rhs_extra)), data=d)
  c0 <- summary(m0)$coefficients; c1 <- summary(m1)$coefficients
  vf <- vif_of(m1)
  med_terms <- setdiff(rownames(c1), rownames(c0))
  med_p <- paste(sprintf('%s P=%.3g', med_terms, c1[med_terms, 4]), collapse='; ')
  med_b <- paste(sprintf('%+.4g', c1[med_terms, 1]), collapse='; ')
  rows[[length(rows)+1]] <<- data.frame(
    habitat=habitat, mediator=label, n_grids=nrow(d),
    lat_before=signif(c0['lat_abs','Estimate'],3), p_before=signif(c0['lat_abs','Pr(>|t|)'],3),
    lat_after=signif(c1['lat_abs','Estimate'],3), p_after=signif(c1['lat_abs','Pr(>|t|)'],3),
    med_coef=med_b, med_p=med_p, vif_max=signif(vf[1],3), vif_lat=signif(vf[2],3))
}

add('soil_natural', 'pH', 'soil_ph + I(soil_ph^2)', 'soil pH (linear + quadratic)')
add('soil_natural', 'SOC', 'log_soc', 'soil organic carbon (log)')
add('soil_natural', 'climate', 'bio1 + log(bio12) + bio4', 'climate (BIO1 + log BIO12 + BIO4)')
add('soil_agricultural', 'pH', 'soil_ph + I(soil_ph^2)', 'soil pH (linear + quadratic)')
add('soil_agricultural', 'SOC', 'log_soc', 'soil organic carbon (log)')
add('plant_rhizosphere', 'pH', 'soil_ph + I(soil_ph^2)', 'soil pH (linear + quadratic)')
add('plant_rhizosphere', 'SOC', 'log_soc', 'soil organic carbon (log)')
add('plant_rhizosphere', 'BIO4', 'bio4', 'temperature seasonality (BIO4)')
add('marine_planktonic', 'SST', 'sst', 'sea-surface temperature')
add('marine_planktonic', 'nitrate', 'log_nit', 'nitrate (log)')
add('freshwater', 'climate', 'bio1 + log(bio12) + bio4', 'climate (BIO1 + log BIO12 + BIO4)')
add('wastewater', 'BIO1', 'bio1', 'mean temperature (BIO1)')
add('human_gut', 'BIO1', 'bio1', 'mean temperature (BIO1)')
add('animal_gut', 'BIO1', 'bio1', 'mean temperature (BIO1)')

# soil pH x latitude interaction (R3 requested)
d <- env[env$habitat=='soil_natural' & !is.na(env$soil_ph), ]
mi <- lm(log_rich ~ lat_abs * soil_ph + log_effort + tech_frac_wgs, data=d)
ci <- summary(mi)$coefficients
rows[['ph_interaction']] <- data.frame(
  habitat='soil_natural', mediator='pH x latitude interaction', n_grids=nrow(d),
  lat_before=NA, p_before=NA, lat_after=NA, p_after=NA,
  med_coef=sprintf('%+.4g', ci['lat_abs:soil_ph','Estimate']),
  med_p=sprintf('interaction P=%.3g', ci['lat_abs:soil_ph','Pr(>|t|)']),
  vif_max=NA, vif_lat=NA)

# wastewater development spec (population + GDP + sanitation; no effort/tech) and variant with them
ww <- env[env$habitat=='wastewater' & !is.na(env$sanit_basic), ]
ww <- merge(ww, p06[p06$habitat=='wastewater', c('grid_id','pop_1deg')], by='grid_id', all.x=TRUE)
ww <- ww[!is.na(ww$pop_1deg) & !is.na(ww$gdp_pc), ]
ww$log_pop1deg <- log10(ww$pop_1deg); ww$log_gdp <- log10(ww$gdp_pc)
for (variant in c('dev only', 'dev + effort/tech')) {
  base_rhs <- if (variant == 'dev only') 'log_rich ~ lat_abs' else BASE
  m0 <- lm(as.formula(base_rhs), data=ww)
  m1 <- lm(as.formula(paste(base_rhs, '+ log_pop1deg + log_gdp + sanit_basic')), data=ww)
  c0 <- summary(m0)$coefficients; c1 <- summary(m1)$coefficients
  vf <- vif_of(m1)
  mt <- c('log_pop1deg','log_gdp','sanit_basic')
  rows[[paste0('ww_', variant)]] <- data.frame(
    habitat='wastewater', mediator=paste('development indicators (', variant, ')'), n_grids=nrow(ww),
    lat_before=signif(c0['lat_abs','Estimate'],3), p_before=signif(c0['lat_abs','Pr(>|t|)'],3),
    lat_after=signif(c1['lat_abs','Estimate'],3), p_after=signif(c1['lat_abs','Pr(>|t|)'],3),
    med_coef=paste(sprintf('%+.4g', c1[mt,1]), collapse='; '),
    med_p=paste(sprintf('%s P=%.3g', mt, c1[mt,4]), collapse='; '),
    vif_max=signif(vf[1],3), vif_lat=signif(vf[2],3))
}
# urban/built development spec (no gradient; completeness)
add('urban_built', 'dev', 'log(pop) + log(gdp_pc) + sanit_basic', 'development indicators')

res <- do.call(rbind, rows)
write.csv(res, '/workspace/rev/mediation_sequences.csv', row.names=FALSE)
print(res[, c('habitat','mediator','n_grids','lat_before','p_before','lat_after','p_after','vif_max')], row.names=FALSE)
cat('SEQ_DONE\n')
