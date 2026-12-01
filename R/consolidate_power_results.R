# Combine completed power jobs without altering their per-replicate records.
consolidate_power_results <- function(a_dir,b_dir,out) {
a <- readRDS(file.path(a_dir,'power_results.rds'))
b <- readRDS(file.path(b_dir,'power_results.rds'))
procedures <- unique(a$runs$procedure)
stopifnot(setequal(procedures,b$runs$procedure),a$config$iterations==b$config$iterations,
 nrow(a$runs)==length(a$config$patterns)*length(a$config$sample_sizes)*a$config$iterations*length(procedures),
 nrow(b$runs)==length(b$config$patterns)*length(b$config$sample_sizes)*b$config$iterations*length(procedures))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
runs <- rbind(a$runs,b$runs)
summary <- rbind(a$summary,b$summary)
paired <- rbind(a$paired,b$paired)
configurations <- unique(runs[c('pattern','N')])$pattern
stopifnot(!anyDuplicated(runs[c('pattern','N','run','procedure')]),nrow(summary)==length(configurations)*length(procedures),
 NROW(paired)==length(configurations)*choose(length(procedures),2))
config <- list(generator='RI',n_visits=4L,iterations=a$config$iterations,sample_sizes=a$config$sample_sizes,
 RI=a$config$RI,alpha=.05,effect_rms=.45,
 patterns=c(a$config$patterns,b$config$patterns),
 configuration_files=c(original='config_crossing.rds',noncrossing='config_noncrossing.rds'))
saveRDS(list(config=config,runs=runs,summary=summary,paired=paired),file.path(out,'power_results.rds'))
write.csv(summary,file.path(out,'power_summary.csv'),row.names=FALSE)
if(!is.null(paired)) write.csv(paired,file.path(out,'paired_power_differences.csv'),row.names=FALSE)
write.csv(subset(runs,status=='failed'),file.path(out,'failed_tests.csv'),row.names=FALSE)
write.csv(subset(runs,status=='warning'),file.path(out,'integration_warnings.csv'),row.names=FALSE)
truth <- rbind(read.csv(file.path(a_dir,'population_treatment_PI.csv')),read.csv(file.path(b_dir,'population_treatment_PI.csv')))
write.csv(truth,file.path(out,'population_treatment_PI.csv'),row.names=FALSE)
saveRDS(config,file.path(out,'config.rds'));dput(config,file=file.path(out,'config.R'))
for(n in c('crossing','noncrossing')) {
 path <- if(n=='crossing')a_dir else b_dir
 for(ext in c('rds','R'))file.copy(file.path(path,paste0('config.',ext)),file.path(out,paste0('config_',n,'.',ext)),overwrite=TRUE)
 file.copy(file.path(path,'sessionInfo.txt'),file.path(out,paste0('sessionInfo_',n,'.txt')),overwrite=TRUE)
}
if(file.exists(file.path(b_dir,'paired_noncrossing_vs_crossing.csv')))
 file.copy(file.path(b_dir,'paired_noncrossing_vs_crossing.csv'),file.path(out,'paired_noncrossing_vs_crossing.csv'),overwrite=TRUE)
dir.create(file.path(out,'checkpoints'),showWarnings=FALSE)
for(path in c(a_dir,b_dir)) {
 files <- list.files(path,pattern='^completed_.*[.]rds$',full.names=TRUE)
 stopifnot(all(file.copy(files,file.path(out,'checkpoints'),overwrite=TRUE)))
}
check <- readRDS(file.path(out,'power_results.rds'))
stopifnot(identical(check$runs[seq_len(nrow(a$runs)),],a$runs))
z <- check$runs[nrow(a$runs)+seq_len(nrow(b$runs)),];rownames(z) <- rownames(b$runs)
stopifnot(identical(z,b$runs))
writeLines(c(paste('Merged',nrow(runs)/length(procedures),'power datasets /',nrow(runs),'test records: PASS'),
 'Per-replicate records preserved exactly for both completed studies: PASS',
 paste('Checkpoints and original configurations retained:',length(configurations),'configurations')),
 file.path(out,'consolidation_checks.txt'))
cat('Power results consolidated and record-for-record checked.\n')

 invisible(out)
}
