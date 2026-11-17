# Refit the final analysis and write numerical outputs only.
analyse_shoulder <- function(output_dir='output/shoulder',validate=TRUE) {
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  source('R/shoulder_final_fit.R');source('R/shoulder_inference.R')
  fit <- fit_shoulder_final(validate=validate)
  saveRDS(fit,file.path(output_dir,'fit.rds'))
  visit <- infer_visit_effects(fit)
  write.csv(visit,file.path(output_dir,'visit_effects.csv'),row.names=FALSE)
  combined <- write_combined_results(output_dir)
  b <- fit$beta[fit$treatment_terms]
  V <- fit$covariance[fit$treatment_terms,fit$treatment_terms,drop=FALSE]
  k <- length(b);pairs <- combn(k,2)
  L <- rbind(diag(k)-1/k,diag(k)[pairs[1,],]-diag(k)[pairs[2,],])
  stopifnot(k==6,fit$df==40,nrow(combined)==21,nrow(visit)==6,
    max(abs(visit$estimate-b))<1e-6,
    max(abs(visit$SE-sqrt(diag(V))))<1e-6,
    max(abs(combined$logit_PI_difference-drop(L%*%b)))<1e-6,
    max(abs(combined$SE-sqrt(diag(L%*%V%*%t(L)))))<1e-6)
  primary <- combined[which.max(abs(combined$t)),]
  table <- data.frame(panel=c('A','A',rep('B',6)),
    comparison=c('Global treatment-effect constancy (21 contrasts)',primary$contrast,visit$visit),
    logit_PI_difference=c(NA,primary$logit_PI_difference,rep(NA,6)),
    abs_t=c(abs(primary$t),abs(primary$t),rep(NA,6)),
    PI=c(NA,NA,visit$PI),simultaneous_lower=c(NA,NA,visit$simultaneous_lower),
    simultaneous_upper=c(NA,NA,visit$simultaneous_upper),
    p_single_step=c(primary$p_single_step,primary$p_single_step,visit$p_single_step),df=40)
  write.csv(table,file.path(output_dir,'Table_1.csv'),row.names=FALSE)
  invisible(table)
}
