#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2); library(readr); library(dplyr); library(cowplot)})
root <- commandArgs(trailingOnly=TRUE)[1]
layout_device <- tempfile(fileext='.pdf')
grDevices::cairo_pdf(layout_device,family='Helvetica')
data <- read_tsv(file.path(root,'primary_results.tsv'),show_col_types=FALSE)
design <- read_tsv(file.path(root,'figure_selection.tsv'),show_col_types=FALSE) %>%
  filter(included) %>% arrange(figure_order)
group_number <- match(design$figure_group,unique(design$figure_group))
design$y <- rev(seq_len(nrow(design))) + (max(group_number)-group_number)*.90
data <- inner_join(data,select(design,id,y,figure_order,figure_group,figure_group_label,figure_label),by='id') %>%
  arrange(figure_order,match(metric,c('r_direct_population','r_direct_avg_NTC','sqrt_var_ratio_population_direct')))
sections <- design %>% group_by(figure_group,figure_group_label) %>%
  summarise(top=max(y)+.67,bottom=min(y)-.48,.groups='drop')
colours <- c(A='#287BA4', B='#85529A', C='#23806C', D='#A04373')
limits_y <- c(.4,max(sections$top)+.45)
parameter_math <- function(label) {
  replacements <- c('h0\u00b2'='h[0]^2','r_AM'='r[plain(AM)]','F_ST'='F[plain(ST)]',
                    'e0'='e[0]','V_S'='V[S]','V_P,0'="V[P*','*0]",'v_I'='v[I]','r_I'='r[I]')
  value <- encodeString(label,quote='"')
  for (key in names(replacements)) {
    value <- gsub(key,paste0('"*',replacements[[key]],'*"'),value,fixed=TRUE)
  }
  value
}
label_lines <- bind_rows(lapply(seq_len(nrow(design)),function(i) {
  lines <- strsplit(design$figure_label[i],'\n',fixed=TRUE)[[1]]
  tibble(y=design$y[i]+if (length(lines)==2) c(.20,-.20) else 0,
         label=vapply(lines,parameter_math,character(1)))
}))
common <- theme_classic(base_size=8,base_family='Helvetica') +
  theme(axis.title=element_blank(),axis.text=element_text(colour='black'),
        axis.line.y=element_blank(),axis.ticks.y=element_blank(),
        axis.text.y=element_blank(),plot.title=element_text(size=8,face='bold',hjust=.5),
        plot.margin=margin(3,2,2,2),legend.position='none')
label_plot <- ggplot(design,aes(0,y)) +
  geom_text(aes(label=id),hjust=0,size=2.25,colour='grey45',family='Helvetica') +
  geom_text(data=label_lines,aes(x=.08,label=label),hjust=0,size=2.50,
            parse=TRUE,family='Helvetica') +
  geom_text(data=sections,aes(0,top,label=figure_group_label,colour=figure_group),hjust=0,
            fontface='bold',size=2.65,family='Helvetica') +
  scale_colour_manual(values=colours) +
  scale_y_continuous(limits=limits_y,expand=expansion(mult=0)) +
  scale_x_continuous(limits=c(0,1),expand=expansion(mult=0)) +
  labs(title=expression(atop(bold('Scenario parameters'),h[0]^2*' = 0.5 unless stated'))) + common +
  theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),axis.line.x=element_blank(),
        plot.title=element_text(hjust=0),plot.margin=margin(3,1,2,0)) +
  coord_cartesian(clip='off')
metrics <- c('r_direct_population','r_direct_avg_NTC','sqrt_var_ratio_population_direct')
titles <- c('DGE-population\ncorrelation','DGE-average NTC\ncorrelation','RMS population/DGE\nratio (log scale)')
plots <- lapply(seq_along(metrics),function(i) {
  d <- filter(data,metric==metrics[i])
  p <- ggplot(d,aes(mean_estimate,y,colour=figure_group)) +
    geom_rect(data=transform(sections,xleft=ifelse(i==3,.01,-Inf)),aes(xmin=xleft,xmax=Inf,ymin=bottom,ymax=top-.27),
              fill='grey97',colour=NA,inherit.aes=FALSE) +
    geom_vline(xintercept=ifelse(i==2,0,1),colour='grey65',linetype='dashed',linewidth=.30) +
    geom_errorbar(aes(xmin=ci_lower,xmax=ci_upper),orientation='y',width=.17,linewidth=.42,na.rm=TRUE) +
    geom_point(size=1.65,shape=16,na.rm=TRUE) +
    scale_colour_manual(values=colours) +
    scale_y_continuous(limits=limits_y,expand=expansion(mult=0)) +
    labs(title=titles[i]) + common
  if (i==3) {
    stopifnot(all(d$ci_lower[!is.na(d$ci_lower)]>0))
    p <- p + scale_x_log10(breaks=c(.7,1,1.5,2,3,4),labels=c('0.7','1','1.5','2','3','4'),
                           limits=range(c(.68,4.4,d$ci_lower,d$ci_upper),na.rm=TRUE),
                           expand=expansion(mult=.02),oob=scales::squish_infinite)
  } else if (i==1) {
    p <- p + scale_x_continuous(breaks=c(.25,.5,.75,1),limits=range(c(.18,1.025,d$ci_lower,d$ci_upper),na.rm=TRUE),
                               expand=expansion(mult=.015))
  } else {
    p <- p + scale_x_continuous(breaks=c(-1,-.5,0,.5,1),limits=range(c(-1.08,1.08,d$ci_lower,d$ci_upper),na.rm=TRUE),
                               expand=expansion(mult=.015)) +
      geom_text(data=filter(d,undefined_by_model),aes(x=0,label='undefined'),colour='grey50',
                size=2.25,fontface='italic',show.legend=FALSE,na.rm=TRUE)
  }
  p
})
figure <- plot_grid(plotlist=c(list(label_plot),plots),nrow=1,align='h',axis='tb',
                    rel_widths=c(2.05,1,1,1))
dir.create(file.path(root,'figures'),showWarnings=FALSE)
height_mm <- nrow(design)*6.8 + nrow(sections)*5.0 + 12
ggsave(file.path(root,'figures','all_simulation_scenarios.pdf'),figure,width=183,height=height_mm,units='mm',device=cairo_pdf,bg='white')
ggsave(file.path(root,'figures','all_simulation_scenarios.png'),figure,width=183,height=height_mm,units='mm',dpi=300,bg='white')
write_delim(data,file.path(root,'figures','all_simulation_scenarios_plot_data.tsv'),
            delim='\t',quote='needed',na='NA')
grDevices::dev.off()
unlink(layout_device)
