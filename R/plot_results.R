# Generate new plots locally; no article source or publication figures required.
plot_results <- function(output_dir='output/plots') {
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  options(lspim.revision.helpers_only=TRUE);source('R/LSPIM_revision_typeI.R')
  method_labels <- c(PIM = "PIM", PIM_adj = "Adjusted PIM",
                      GEE_SA = "GEE", PGEE_SA = "PGEE",
                      GEE = "GEE + FW", PGEE = "LSPIM", Lachin = "Lachin")
  procedure_labels <- c(Global = "Global Wald", Holm = "Holm",
                         Single_step = "Single-step", Tukey = "Tukey-type",
                         Combined = "Combined", Lachin = "Lachin")
  family_labels <- c(Visit_mean = "Visit versus average",
                      All_pairs = "Pairwise visit contrasts",
                      Temporal_difference = "Difference in temporal effects")
  model_ids <- setdiff(names(method_labels), "Lachin")
  point_shapes <- c(PIM = 1, PIM_adj = 2, GEE_SA = 0,
                     PGEE_SA = 5, GEE = 16, PGEE = 17)
  line_types <- c(PIM = "dotted", PIM_adj = "dotdash", GEE_SA = "longdash",
                   PGEE_SA = "twodash", GEE = "solid", PGEE = "dashed")
  contrast_label <- function(x, family) {
    x <- sub(" - coefficient mean", " vs. average", x, fixed = TRUE)
    x[family == "Temporal_difference"] <- "Difference in temporal effects"
    x
  }

  draw_page <- function(dat, contrasts, file) {
    grDevices::pdf(file, width = 7, height = 2.15 * length(contrasts) + 0.65)
    on.exit(grDevices::dev.off(), add = TRUE)
    slots <- matrix(seq_len(2 * length(contrasts)), ncol = 2, byrow = TRUE)
    graphics::layout(rbind(slots, rep(max(slots) + 1L, 2)),
                     heights = c(rep(2.15, length(contrasts)), 0.65))
    sizes <- sort(unique(dat$N))
    for (contrast in contrasts) {
      subset <- dat[dat$contrast == contrast, , drop = FALSE]
      for (measure in c("bias", "variance_ratio")) {
        target <- if (measure == "bias") 0 else 1
        title <- if (measure == "bias") "Bias" else "Variance ratio"
        graphics::par(mar = c(3.4, 3.6, 1.9, 0.6), mgp = c(1.8, 0.55, 0))
        graphics::plot(range(sizes), range(c(subset[[measure]], target), finite = TRUE),
                       type = "n", xlab = "Total number of subjects", ylab = "",
                       xaxt = "n", cex.lab = 0.75, cex.axis = 0.75)
        graphics::axis(1, at = sizes, labels = sizes, las = 2, cex.axis = 0.68)
        graphics::abline(h = target, lty = "dashed", col = "grey55")
        for (method in model_ids) {
          series <- subset[subset$model == method, , drop = FALSE]
          series <- series[order(series$N), , drop = FALSE]
          graphics::lines(series$N, series[[measure]], type = "o",
                          lty = line_types[[method]], pch = point_shapes[[method]],
                          cex = 0.62, lwd = 0.95)
        }
        graphics::title(main = paste(contrast_label(contrast, subset$family[1]), "|", title),
                        cex.main = 0.8, font.main = 1)
      }
    }
    graphics::par(mar = rep(0, 4))
    graphics::plot.new()
    graphics::legend("center", legend = unname(method_labels[model_ids]),
                     pch = point_shapes[model_ids], lty = line_types[model_ids],
                     bty = "n", ncol = 3, cex = 0.85)
  }


  for(scenario in c('RI','PO')) {
    cfg <- readRDS(file.path('config',paste0(scenario,'.rds')))
    tests <- read.csv(file.path('reference',paste0('typeI_',scenario),'typeI_summary.csv'))
    diagnostics <- read.csv(file.path('reference',paste0('typeI_',scenario),'contrast_variance_summary.csv'))
    for(hypothesis in c('treatment','time')) for(calibration in c('Finite','Asymptotic')) {
      p <- revision_plot(tests,cfg,hypothesis,calibration,'Null_band')
      ggplot2::ggsave(file.path(output_dir,paste(scenario,hypothesis,calibration,'pdf',sep='.')),
        p,width=11.5,height=if(hypothesis=='treatment')7.5 else 5)
    }
    for(family in names(family_labels)) {
      dat <- diagnostics[diagnostics$family==family & diagnostics$model %in% model_ids,,drop=FALSE]
      contrasts <- sort(unique(dat$contrast))
      pages <- split(contrasts,ceiling(seq_along(contrasts)/3))
      for(page in seq_along(pages))draw_page(dat,pages[[page]],
        file.path(output_dir,paste(scenario,family,page,'pdf',sep='.')))
    }
  }
  plot_power(output_dir)
  invisible(output_dir)
}

plot_power <- function(output_dir) {
 cfg <- readRDS('config/power_crossing.rds')
 s <- read.csv('reference/power/power_summary.csv')
 patterns <- c(Gradual='Gradual crossing',Delayed='Delayed change',One_visit='Final-visit change',Gradual_noncrossing='Gradual non-crossing')
 methods <- c(Single_step='Visit versus average',Tukey='Pairwise (Tukey-type)',Combined='Combined')
 s$alternative <- factor(patterns[s$pattern],levels=unname(patterns[c('Gradual','Gradual_noncrossing','Delayed','One_visit')]))
 s$method <- factor(methods[s$procedure],levels=unname(methods))
 p <- ggplot2::ggplot(s,ggplot2::aes(N,power,colour=method,shape=method,linetype=method))+
  ggplot2::geom_errorbar(ggplot2::aes(ymin=lower,ymax=upper),width=.5,alpha=.65,linewidth=.3)+
  ggplot2::geom_line(linewidth=.5)+ggplot2::geom_point(size=1.8)+ggplot2::facet_wrap(~alternative,ncol=2)+
  ggplot2::scale_x_continuous(breaks=cfg$sample_sizes)+
  ggplot2::scale_y_continuous(limits=c(0,1),breaks=seq(0,1,.2),labels=function(x)paste0(100*x,'%'))+
  ggplot2::scale_colour_manual(values=c('black','grey40','grey65'))+
  ggplot2::scale_shape_manual(values=c(1,2,16))+
  ggplot2::scale_linetype_manual(values=c('dotted','dashed','solid'))+
  ggplot2::theme_bw(base_size=12)+ggplot2::theme(legend.position='bottom',
   panel.grid.minor=ggplot2::element_blank(),axis.text.x=ggplot2::element_text(angle=45,hjust=1),
   legend.key.width=grid::unit(1.1,'cm'))+
  ggplot2::labs(x='Total number of subjects',y='Power',colour=NULL,shape=NULL,linetype=NULL)
 ggplot2::ggsave(file.path(output_dir,'power_RI_single_step.pdf'),p,width=9,height=7.2)
 invisible(NULL)
}
