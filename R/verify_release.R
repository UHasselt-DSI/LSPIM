# Checks compact reference values and, optionally, a fresh shoulder reanalysis.
verify_release <- function(check_output=FALSE) {
  sizes <- c(16,18,20,24,26,30,40,50,60)
  models <- c('PIM','PIM_adj','GEE_SA','PGEE_SA','GEE','PGEE','Lachin')
  report <- character()
  for(which in c('RI','PO')) {
    cfg <- readRDS(file.path('config',paste0(which,'.rds')))
    stopifnot(cfg$generator==which,cfg$iterations==10000L,cfg$seed==1L,
      cfg$n_visits==4L,identical(as.numeric(cfg$sample_sizes),sizes),
      all(cfg$n_control==sizes/2),!cfg$common_null)
    folder <- file.path('reference',paste0('typeI_',which))
    s <- read.csv(file.path(folder,'typeI_summary.csv'))
    v <- read.csv(file.path(folder,'contrast_variance_summary.csv'))
    stopifnot(all(s$model %in% models),all(v$model %in% models),
      all(s$n_total==10000L),all(s$n_valid+s$n_failed==s$n_total),setequal(s$N,sizes),
      max(abs(s$rejection_rate-s$n_rejected/s$n_valid),na.rm=TRUE)<1e-14,
      all(v$n_total==10000),all(v$n_valid+v$n_failed==v$n_total))
    report <- c(report,paste(which,'exact final design, reported methods and reference summaries: PASS'))
  }
  a <- readRDS('config/power_crossing.rds');b <- readRDS('config/power_noncrossing.rds')
  stopifnot(a$iterations==10000,b$iterations==10000,
    identical(names(a$patterns),c('Gradual','Delayed','One_visit')),
    identical(names(b$patterns),'Gradual_noncrossing'),
    a$seed==b$seed,identical(as.numeric(a$sample_sizes),sizes),
    identical(as.numeric(b$sample_sizes),sizes),
    all(plogis(b$patterns[[1]])>.5),
    max(abs(diff(a$patterns$Gradual)-diff(b$patterns[[1]])))<1e-14)
  s <- read.csv('reference/power/power_summary.csv')
  stopifnot(nrow(s)==108,all(s$attempted==10000),all(s$valid+s$failed==10000),
    !anyDuplicated(s[c('pattern','N','procedure')]),setequal(s$N,sizes),
    setequal(s$pattern,c(names(a$patterns),names(b$patterns))),
    setequal(s$procedure,c('Single_step','Tukey','Combined')),
    max(abs(s$power-s$rejected/s$valid))<1e-14)
  truth <- read.csv('reference/power/population_treatment_PI.csv')
  patterns <- c(a$patterns,b$patterns)
  stopifnot(all(vapply(names(patterns),function(n)
    max(abs(truth$PI[truth$pattern==n]-plogis(patterns[[n]])))<1e-14,logical(1))))
  report <- c(report,'Four power scenarios, target PIs and 360,000 attempted datasets: PASS')
  wald <- read.csv('reference/power/global_wald_summary.csv')
  stopifnot(nrow(wald)==36L,all(wald$procedure=='Global'),
    !anyDuplicated(wald[c('pattern','N')]),
    setequal(wald$pattern,names(patterns)),setequal(wald$N,sizes),
    all(wald$attempted==10000L),all(wald$valid+wald$failed==wald$attempted),
    all(wald$power>=0 & wald$power<=1),
    max(abs(wald$power-wald$rejected/wald$valid))<1e-14)
  report <- c(report,'Finite-sample LSPIM global Wald power summary, 360,000 attempted tests: PASS')
  raw <- read.csv('data/shoulder_raw.csv')
  e <- new.env();utils::data('shoulder',package='nparLD',envir=e)
  stopifnot(identical(lapply(raw,as.character),lapply(as.data.frame(e$shoulder),as.character)),
    nrow(raw)==246,length(unique(raw$subject))==41,!anyDuplicated(raw[c('subject','time')]))
  visit <- read.csv('reference/shoulder/visit_effects.csv')
  table <- read.csv('reference/shoulder/Table_1.csv')
  combined <- read.csv('reference/shoulder/combined_contrasts.csv')
  stopifnot(nrow(visit)==6,nrow(combined)==21,all(visit$df==40),
    all(round(visit$p_single_step,4)==c(.6155,.0172,.0076,.0053,.0097,.0744)),
    round(table$p_single_step[table$panel=='A'][1],3)==.042,
    sum(combined$p_single_step<.05)==1,
    combined$contrast[which.max(abs(combined$t))]=='Day 1 AM vs Day 2 PM')
  report <- c(report,'Public shoulder data and final separate single-step families: PASS')
  hashes <- read.csv('provenance/statistical_source_md5.csv',stringsAsFactors=FALSE)
  stopifnot(identical(unname(tools::md5sum(hashes$file)),hashes$md5))
  report <- c(report,'Statistical source fingerprints: PASS')
  if(check_output) {
    for(name in c('Table_1.csv','visit_effects.csv','combined_contrasts.csv','model_coefficients.csv')) {
      ref <- read.csv(file.path('reference/shoulder',name))
      out <- read.csv(file.path('output/shoulder',name))
      stopifnot(identical(names(ref),names(out)),nrow(ref)==nrow(out))
      for(column in names(ref)) {
        if(is.numeric(ref[[column]])) {
          stopifnot(identical(is.na(ref[[column]]),is.na(out[[column]])))
          tol <- if(grepl('p_',column))5e-4 else 1e-6
          stopifnot(all(abs(ref[[column]]-out[[column]])<tol | is.na(ref[[column]])))
        } else stopifnot(identical(ref[[column]],out[[column]]))
      }
    }
    out <- read.csv('output/shoulder/Table_1.csv')
    stopifnot(all(round(table$PI[table$panel=='B'],3)==round(out$PI[out$panel=='B'],3)),
      all(round(table$simultaneous_lower[table$panel=='B'],3)==round(out$simultaneous_lower[out$panel=='B'],3)),
      all(round(table$simultaneous_upper[table$panel=='B'],3)==round(out$simultaneous_upper[out$panel=='B'],3)),
      all(round(table$p_single_step[table$panel=='B'],4)==round(out$p_single_step[out$panel=='B'],4)),
      round(out$p_single_step[1],3)==.042)
    report <- c(report,'Fresh shoulder outputs agree with reference values and reported Table 1 precision: PASS')
  }
  dir.create('verification',showWarnings=FALSE)
  writeLines(report,'verification/release_checks.txt');cat(paste(report,collapse='\n'),'\n')
  invisible(TRUE)
}
