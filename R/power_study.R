# Power for treatment-PI constancy only. Historical null engine is unchanged.
power_patterns <- function(rms=.45, base_pi) {
  shapes <- list(Gradual=c(-1.5,-.5,.5,1.5), Delayed=c(-1,-1,1,1),
                 One_visit=c(-1,-1,-1,3))
  lapply(shapes,function(z) qlogis(base_pi)+rms*z/sqrt(mean(z^2)))
}

power_generate <- function(N, pattern, run, cfg) {
  # Independent replicate streams, common random numbers across sample sizes.
  set.seed(as.integer(cfg$seed + match(pattern,names(cfg$patterns))*100000L + run))
  group <- rep(c(0,1),each=N/2)
  random_effects <- mvtnorm::rmvnorm(N,c(0,0),diag(c(.8^2,cfg$RI$random_intercept_sd^2)))
  errors <- matrix(rnorm(N*4,sd=cfg$RI$residual_sd),N,4,byrow=TRUE)
  pi <- plogis(cfg$patterns[[pattern]])
  shift <- sqrt(2*(cfg$RI$residual_sd^2+cfg$RI$random_intercept_sd^2))*qnorm(pi)
  Y <- matrix(cfg$RI$intercept+cfg$RI$time*rep(1:4,N)+
                rep(group,each=4)*rep(shift,N),N,4,byrow=TRUE)+errors+random_effects[,2]
  list(Y=Y,group=group)
}

power_procedures <- c('Single_step','Tukey','Combined')

power_replicate <- function(N,pattern,run,cfg,validate=FALSE,procedures=power_procedures) {
  dat <- power_generate(N,pattern,run,cfg)
  pair <- revision_pairs(dat$Y,dat$group)
  warnings <- character()
  model <- tryCatch(withCallingHandlers({
    f <- fit_fast_checked(pair$dat,'PGEE',validate=validate)$fit
    if(!is.null(f$FW_error)) stop(f$FW_error)
    list(b=f$beta,V=f$V_raw)
  },warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),
  error=function(e) list(error=conditionMessage(e)))
  contrasts <- revision_contrasts(4)$treatment[procedures]
  do.call(rbind,lapply(names(contrasts),function(procedure) {
    seed <- as.integer(1000000L+cfg$seed+run)
    result <- revision_test(model,contrasts[[procedure]],procedure,'Finite',N,cfg,seed)
    original_p <- result$p_value; refined <- FALSE
    # Only improve integration when its reported error could affect a decision.
    # The statistical test and reference distribution are identical to the paper.
    if(is.finite(original_p) && is.finite(result$integration_error) &&
       abs(original_p-cfg$alpha)<=max(2*result$integration_error,1e-4)) {
      accurate <- cfg;accurate$maxpts <- cfg$refine_maxpts
      result <- revision_test(model,contrasts[[procedure]],procedure,'Finite',N,accurate,seed)
      refined <- TRUE
    }
    cbind(data.frame(pattern=pattern,N=N,run=run,procedure=procedure,refined=refined,
      initial_p=original_p,fit_warning=paste(unique(warnings),collapse='; ')),result)
  }))
}

power_job <- function(job,cfg,procedures) {
  do.call(rbind,lapply(job$runs,function(r) power_replicate(job$N,job$pattern,r,cfg,procedures=procedures)))
}

power_config <- function(iterations=1000L,workers=7L) {
  archived <- readRDS('config/RI.rds')
  base_pi <- pnorm(archived$RI$treatment/sqrt(2*(archived$RI$residual_sd^2+archived$RI$random_intercept_sd^2)))
  list(iterations=iterations,workers=workers,sample_sizes=archived$sample_sizes,
    RI=archived$RI,seed=1L,alpha=.05,n_visits=4L,effect_rms=.45,base_pi=base_pi,
    patterns=power_patterns(.45,base_pi),maxpts=archived$maxpts,abseps=archived$abseps,
    refine_maxpts=2000000L,batch_size=20L)
}

power_summary <- function(runs) {
  groups <- split(runs,interaction(runs$pattern,runs$N,runs$procedure,drop=TRUE))
  do.call(rbind,lapply(groups,function(x) {
    valid <- is.finite(x$p_value)&!is.na(x$reject);m <- sum(valid);k <- sum(x$reject[valid])
    ci <- if(m) binom.test(k,m)$conf.int else c(NA_real_,NA_real_)
    data.frame(pattern=x$pattern[1],N=x$N[1],procedure=x$procedure[1],
      attempted=nrow(x),valid=m,failed=nrow(x)-m,rejected=k,power=if(m)k/m else NA_real_,
      mcse=if(m)sqrt((k/m)*(1-k/m)/m) else NA_real_,lower=ci[1],upper=ci[2],
      warnings=sum(x$status=='warning'),refined=sum(x$refined),
      borderline=sum(valid & abs(x$p_value-.05)<=x$integration_error,na.rm=TRUE))
  }))
}

power_paired <- function(runs) {
  procedures <- intersect(c(power_procedures,'Global'),unique(runs$procedure))
  if(length(procedures)<2L) return(NULL)
  comparisons <- combn(procedures,2,simplify=FALSE)
  groups <- split(runs,interaction(runs$pattern,runs$N,drop=TRUE))
  do.call(rbind,lapply(groups,function(x) do.call(rbind,lapply(comparisons,function(cmp) {
    a <- subset(x,procedure==cmp[1]); b <- subset(x,procedure==cmp[2])
    z <- merge(a[c('run','reject')],b[c('run','reject')],by='run',suffixes=c('_a','_b'))
    z <- z[complete.cases(z),];d <- as.numeric(z$reject_a)-as.numeric(z$reject_b)
    difference <- if(length(d)) mean(d) else NA_real_;se <- if(length(d)>1) sd(d)/sqrt(length(d)) else NA_real_
    data.frame(pattern=x$pattern[1],N=x$N[1],method_a=cmp[1],method_b=cmp[2],
      jointly_valid=length(d),difference=difference,mcse=se,
      lower=max(-1,difference-qnorm(.975)*se),upper=min(1,difference+qnorm(.975)*se),
      a_only=sum(d==1),b_only=sum(d== -1))
  }))))
}

power_outputs <- function(runs,cfg,outdir) {
  summary <- power_summary(runs);paired <- power_paired(runs)
  write.csv(summary,file.path(outdir,'power_summary.csv'),row.names=FALSE)
  if(!is.null(paired)) write.csv(paired,file.path(outdir,'paired_power_differences.csv'),row.names=FALSE)
  write.csv(subset(runs,status=='failed'),file.path(outdir,'failed_tests.csv'),row.names=FALSE)
  write.csv(subset(runs,status=='warning'),file.path(outdir,'integration_warnings.csv'),row.names=FALSE)
  saveRDS(list(config=cfg,runs=runs,summary=summary,paired=paired),file.path(outdir,'power_results.rds'))
  labels <- c(Single_step='Visit versus average',Tukey='Pairwise (Tukey-type)',Combined='Combined',Global='Global Wald')
  summary$method <- factor(labels[summary$procedure],levels=unname(labels[names(labels)%in%summary$procedure]))
  p <- ggplot2::ggplot(summary,ggplot2::aes(N,power,colour=method,shape=method,linetype=method))+
    ggplot2::geom_errorbar(ggplot2::aes(ymin=lower,ymax=upper),width=.5,alpha=.5)+
    ggplot2::geom_line()+ggplot2::geom_point(size=2)+ggplot2::facet_wrap(~pattern,nrow=1)+
    ggplot2::scale_x_continuous(breaks=cfg$sample_sizes)+
    ggplot2::scale_y_continuous(limits=c(0,1),labels=function(x)paste0(100*x,'%'))+
    ggplot2::scale_colour_grey(start=.15,end=.65)+ggplot2::theme_bw(base_size=11)+
    ggplot2::theme(legend.position='bottom',axis.text.x=ggplot2::element_text(angle=45,hjust=1))+
    ggplot2::labs(x='Total number of subjects',y='Power',colour=NULL,shape=NULL,linetype=NULL,
      caption=paste(format(cfg$iterations,big.mark=','),'datasets per pattern and sample size. Pointwise 95% exact binomial Monte Carlo intervals; valid tests only.'))
  ggplot2::ggsave(file.path(outdir,'power_curves.pdf'),p,width=12,height=4.8)
  ggplot2::ggsave(file.path(outdir,'power_curves.png'),p,width=12,height=4.8,dpi=180)
  invisible(list(summary=summary,paired=paired))
}

run_power_study <- function(cfg=power_config(),outdir='results/power_RI',procedures=power_procedures) {
  stopifnot(length(cfg$iterations)==1,cfg$iterations>0,cfg$workers>=1,
    all(cfg$sample_sizes %% 2 == 0),cfg$n_visits==4,
    all(vapply(cfg$patterns,length,integer(1))==4))
  dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  signature <- list(procedures=procedures,config=cfg[setdiff(names(cfg),c('workers','batch_size'))],
    engine=unname(tools::md5sum('R/LSPIM_revision_typeI.R')),
    study=unname(tools::md5sum('R/power_study.R')),
    versions=vapply(c('geessbin','mvtnorm','dplyr'),function(x)as.character(packageVersion(x)),character(1)))
  config_file <- file.path(outdir,'config.rds')
  if(file.exists(config_file)) {
    previous <- readRDS(config_file)
    fields <- setdiff(names(cfg),c('workers','batch_size'))
    if(!identical(previous[fields],cfg[fields])) stop('Output folder already contains a different study configuration.')
  }
  saveRDS(cfg,config_file);dput(cfg,file=file.path(outdir,'config.R'))
  truth <- do.call(rbind,lapply(names(cfg$patterns),function(s) data.frame(pattern=s,visit=1:4,
    logit_PI=cfg$patterns[[s]],PI=plogis(cfg$patterns[[s]]))))
  write.csv(truth,file.path(outdir,'population_treatment_PI.csv'),row.names=FALSE)
  cl <- if(cfg$workers>1) parallel::makePSOCKcluster(cfg$workers) else NULL
  if(!is.null(cl)) {
    on.exit(parallel::stopCluster(cl),add=TRUE)
    parallel::clusterCall(cl,function(root) {
      setwd(root);options(lspim.revision.helpers_only=TRUE)
      source('R/LSPIM_revision_typeI.R');source('R/power_study.R');TRUE
    },getwd())
  }
  chunks <- list()
  for(pattern in names(cfg$patterns)) for(N in cfg$sample_sizes) {
    checkpoint <- file.path(outdir,paste0('completed_',pattern,'_N',N,'.rds'))
    if(file.exists(checkpoint)) {
      x <- readRDS(checkpoint)
      if(!identical(x$signature,signature)) stop('Checkpoint signature mismatch: ',checkpoint)
      chunks[[length(chunks)+1L]] <- x$runs
      message('Resumed ',pattern,' N=',N);next
    }
    # Reference implementation agreement, one dataset per configuration.
    validation <- power_replicate(N,pattern,1L,cfg,validate=TRUE,procedures=procedures)
    if(any(validation$status=='failed')) stop('Reference validation fit/test failed: ',pattern,' N=',N)
    jobs <- lapply(split(seq_len(cfg$iterations),ceiling(seq_len(cfg$iterations)/cfg$batch_size)),
      function(r) list(N=N,pattern=pattern,runs=r))
    started <- proc.time()[[3]]
    result <- if(is.null(cl)) lapply(jobs,power_job,cfg=cfg,procedures=procedures) else parallel::parLapplyLB(cl,jobs,power_job,cfg=cfg,procedures=procedures)
    x <- do.call(rbind,result)
    saveRDS(list(signature=signature,runs=x),paste0(checkpoint,'.tmp'))
    if(!file.rename(paste0(checkpoint,'.tmp'),checkpoint)) stop('Cannot save checkpoint: ',checkpoint)
    chunks[[length(chunks)+1L]] <- x
    write.csv(power_summary(do.call(rbind,chunks)),file.path(outdir,'power_summary_partial.csv'),row.names=FALSE)
    message('Completed ',pattern,' N=',N,': ',round(proc.time()[[3]]-started,1),' seconds')
  }
  runs <- do.call(rbind,chunks)
  stopifnot(nrow(runs)==length(cfg$patterns)*length(cfg$sample_sizes)*cfg$iterations*length(procedures),
    !anyDuplicated(runs[c('pattern','N','run','procedure')]))
  power_outputs(runs,cfg,outdir)
  writeLines(capture.output(sessionInfo()),file.path(outdir,'sessionInfo.txt'))
  invisible(runs)
}
