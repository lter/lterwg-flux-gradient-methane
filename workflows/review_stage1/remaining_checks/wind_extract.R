for (s in c('HARV','TOOL','UNDE')) {
  e<-new.env(); load(paste0('in/',s,'_30min.Rdata'),envir=e); x<-e$min30.list$FluxFoot
  d<-data.frame(SITE_ID=s,timeBgn=x$timeBgn,wd=x$angZaxsErth,x90=x$distXaxs90,qf=x$qfFinl)
  write.csv(d,paste0(s,'_foot.csv'),row.names=FALSE)
}
e<-new.env(); load('in/tf.Rdata',envir=e); L<-e$SITE_DATA_FILTERED_Final_RSHP_ENSEMBLE_storage
for (s in c('HARV','TOOL','UNDE')) { y<-L[[s]]; write.csv(data.frame(SITE_ID=s,t=format(y$time.rounded,'%Y-%m-%d %H:%M:%S',tz='UTC'),tz=attr(y$time.rounded,'tzone'),flux=y$flux_total,fg=y$FG_ENSEMBLE_RSHP),paste0(s,'_flux.csv'),row.names=FALSE) }
