suppressPackageStartupMessages({library(data.table);library(posterior)})
setDTthreads(1L)
m=fread('models.tsv')
d=fread('joint/prior-posterior.tsv');sets=list()
for(cl in c('L','OL'))for(md in c('data','prior')){
 g=m[clock==cl&mode==md]
 y=rbindlist(lapply(seq_len(nrow(g)),function(i){
  f=fread(file.path('clock',g$case[i],'trace.log'),skip='Sample',sep='\t',showProgress=FALSE)
  f=f[Sample>g$steps[i]/5]
  stopifnot(nrow(f)==if(md=='data')9600L else 4800L)
  u=f[['height(long_unmerged)']]
  o=if(cl=='OL') f[['rateOriginal']] else f[['clockRate']]
  data.table(younger=u<1920000,half=o<.5*f[['clockRate']],slower=o<f[['clockRate']],gap500=u<1420000)
 }))
 stopifnot(nrow(g)==8L)
 t1=d[clock==cl&event=='younger']
 stopifnot(sum(y$younger)==t1[[paste0('count_',md)]])
 events=list(gap500=y$gap500)
 if(cl=='OL'){
  stopifnot(sum(y$slower&y$younger)==d[clock=='OL'&event=='joint'][[paste0('count_',md)]])
  events$half_joint=y$half&y$younger
  events$conditional=y$younger&y$slower
 }
 for(k in names(events)){
  z=events[[k]];den=if(k=='conditional')y$slower else rep(TRUE,nrow(y))
  est=sum(z)/sum(den);a=matrix((z-est*den)/mean(den),ncol=8)
  se=mcse_mean(a);rh=rhat(a);ess=ess_bulk(a)
  sets[[paste(cl,md,k)]]=data.table(clock=cl,mode=md,event=k,numerator=sum(z),denominator=sum(den),p=est,mcse=se,rhat=rh,bulk=ess,pass=isTRUE(t1$pass&&se<=.01&&rh<1.01&&ess>=400))
 }
}
fwrite(rbindlist(sets),'joint/sensitivity.tsv',sep='\t')
