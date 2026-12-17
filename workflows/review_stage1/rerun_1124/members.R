suppressMessages(library(dplyr))
e<-new.env(); load("/mnt/user-data/uploads/MaloneLab--Research--FluxGradient/METHANE_v3b_bouchet/METHANE/NEON_GradientFlux_Data_Filter/SITE_DATA_FILTERED_CH4.Rdata",envir=e)
X<-e$SITE_DATA_FILTERED
sel<-read.csv("/mnt/user-data/uploads/MaloneLab--Research--FluxGradient/METHANE_v3b_bouchet/METHANE/CH4_PAIR_SELECTION.csv")
sel<-sel[sel$selected %in% c(TRUE,"TRUE"),c("Site","Approach","dLevelsAminusB","scale_a","scale_b")]
out<-list()
for(s in names(X)){
  d<-X[[s]]; if(is.null(d)||nrow(d)==0) next
  d<-d[d$gas=="CH4" & d$cross_grad_flag!=1 & is.finite(d$FG_mean),]
  k<-sel[sel$Site==s,]; if(nrow(k)==0) next
  d<-inner_join(d,k,by=c("Approach","dLevelsAminusB"))
  # apply S2 rescaling where given
  d$FG<-ifelse(is.finite(d$scale_b), d$scale_a + d$scale_b*d$FG_mean, d$FG_mean)
  t<-as.POSIXct(d$timeEndA.local,tz="UTC"); d$m<-as.integer(format(t,"%m")); d$h<-as.integer(format(t,"%H"))
  # trim extremes per member (99th pct of |FG|)
  r<-d %>% group_by(Approach,dLevelsAminusB) %>% filter(abs(FG)<=quantile(abs(FG),.99,na.rm=TRUE)) %>%
     group_by(Approach,dLevelsAminusB,m,h) %>% summarise(v=mean(FG),.groups="drop") %>%
     group_by(Approach,dLevelsAminusB,m) %>% summarise(v=mean(v),nh=n(),.groups="drop") %>%
     group_by(Approach,dLevelsAminusB) %>% summarise(member_mean=mean(v),months=n(),.groups="drop")
  r$SITE_ID<-s; out[[s]]<-r
}
R<-bind_rows(out); write.csv(R,"member_means.csv",row.names=FALSE); print(R %>% group_by(SITE_ID) %>% summarise(n=n(),mn=mean(member_mean),sd=sd(member_mean)) %>% as.data.frame())
