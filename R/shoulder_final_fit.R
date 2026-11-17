# Final shoulder fit only: reuse the validated PGEE/FW engine, without legacy plots/tests.
fit_shoulder_final <- function(validate=TRUE) {
  for(pkg in c('geessbin','nparLD')) if(!requireNamespace(pkg,quietly=TRUE))stop('Install ',pkg)
  previous <- options(lspim.revision.helpers_only=TRUE)
  on.exit(options(previous),add=TRUE)
  engine <- new.env(parent=globalenv())
  sys.source('R/LSPIM_revision_typeI.R',envir=engine)
  data_env <- new.env(parent=baseenv())
  utils::data('shoulder',package='nparLD',envir=data_env)
  raw <- as.data.frame(data_env$shoulder)
  dat <- data.frame(id=as.integer(factor(raw$subject)),group=ifelse(raw$group1=='N',0L,1L),
                    time=as.integer(raw$time),y=as.numeric(raw$resp))
  stopifnot(nrow(dat)==246,!anyNA(dat),!anyDuplicated(dat[c('id','time')]),
            all(table(dat$id,dat$time)==1),setequal(dat$time,1:6))
  ids <- unique(dat$id[order(dat$group,dat$id)])
  Y <- t(vapply(ids,function(id) {
    rows <- dat[dat$id==id,];rows$y[order(rows$time)]
  },numeric(6)))
  group <- vapply(ids,function(id)unique(dat$group[dat$id==id]),integer(1))
  stopifnot(sum(group==0)==19,sum(group==1)==22)
  # Reverse the pain score so larger values mean better outcomes.
  pair <- engine$revision_pairs(-Y,group)
  fit <- engine$fit_fast_checked(pair$dat,'PGEE',validate=validate)$fit
  if(!is.null(fit$FW_error))stop(fit$FW_error)
  names(fit$beta) <- c('trend_treat','trend_ctrl',paste0('trt_visit',1:6))
  dimnames(fit$V_raw) <- list(names(fit$beta),names(fit$beta))
  list(beta=fit$beta,covariance=fit$V_raw,treatment_terms=paste0('trt_visit',1:6),data=dat,df=40L)
}
