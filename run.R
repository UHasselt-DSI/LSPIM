# Run from the folder containing LSPIM_revision.Rproj.
run_revision <- function(action='help',scenario=NULL,iterations=10000L,workers=7L) {
  if(!file.exists('LSPIM_revision.Rproj'))stop('Run from the project root.')
  switch(action,
    setup={
      packages <- c('dplyr','ggplot2','geessbin','MASS','nparLD','pim','mvtnorm','lpSolve')
      missing <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
      if(length(missing))install.packages(missing,repos='https://cloud.r-project.org')
    },
    check={
      for(path in c('run.R',list.files('R',pattern='[.]R$',full.names=TRUE)))parse(path)
      packages <- c('dplyr','ggplot2','geessbin','MASS','nparLD','pim','mvtnorm','lpSolve')
      missing <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
      if(length(missing))stop('Missing packages: ',paste(missing,collapse=', '))
      cat('R syntax and dependencies: PASS\n')
    },
    verify={source('R/verify_release.R');verify_release()},
    shoulder={source('R/shoulder_analysis.R');analyse_shoulder()},
    plots={source('R/plot_results.R');plot_results()},
    reproduce={
      run_revision('shoulder');run_revision('plots')
      source('R/verify_release.R');verify_release(check_output=TRUE)
    },
    typeI={
      if(is.null(scenario)||!toupper(scenario)%in%c('RI','PO'))stop('Choose RI or PO.')
      stopifnot(iterations>0,workers>0)
      options(lspim.revision.helpers_only=TRUE);source('R/LSPIM_revision_typeI.R')
      cfg <- readRDS(file.path('config',paste0(toupper(scenario),'.rds')))
      cfg$iterations <- as.integer(iterations);cfg$workers <- as.integer(workers)
      cfg$output_root <- 'output/simulations/typeI'
      run_revision_simulation(cfg,normalizePath('R/LSPIM_revision_typeI.R'))
    },
    power=,
    power_wald={
      root <- if(action=='power_wald') 'output/simulations/power_wald' else 'output/simulations/power'
      if(is.null(scenario))scenario <- 'all'
      if(!scenario%in%c('all','crossing','noncrossing'))stop('Choose all, crossing or noncrossing.')
      stopifnot(iterations>0,workers>0)
      options(lspim.revision.helpers_only=TRUE)
      source('R/LSPIM_revision_typeI.R');source('R/power_study.R')
      for(which in if(scenario=='all')c('crossing','noncrossing') else scenario) {
        cfg <- readRDS(file.path('config',paste0('power_',which,'.rds')))
        cfg$iterations <- as.integer(iterations);cfg$workers <- as.integer(workers)
        run_power_study(cfg,file.path(root,which),
          procedures=if(action=='power_wald') 'Global' else power_procedures)
      }
      if(scenario=='all') {
        source('R/consolidate_power_results.R')
        consolidate_power_results(file.path(root,'crossing'),
          file.path(root,'noncrossing'),file.path(root,'combined'))
      }
    },
    {
      if(action!='help')stop('Unknown action: ',action)
      cat('Actions: setup, check, verify, shoulder, plots, reproduce, typeI, power, power_wald\n',
        'Rscript run.R reproduce\nRscript run.R typeI RI 10000 7\nRscript run.R power all 10000 7\n',sep='')
    })
  invisible(NULL)
}
if(sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  run_revision(if(length(args))args[1] else 'help',if(length(args)>1)args[2] else NULL,
    if(length(args)>2)as.integer(args[3]) else 10000L,
    if(length(args)>3)as.integer(args[4]) else 7L)
}
