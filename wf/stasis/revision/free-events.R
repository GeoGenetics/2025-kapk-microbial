suppressPackageStartupMessages({library(data.table);library(posterior);library(coda)})
setDTthreads(1L)
m=fread('models-free20.tsv')
d=fread('joint/prior-posterior.tsv');c0=fread('joint/contrasts.tsv')
sets=list();age=list();dist=list()
for(cl in c('F27','F54'))for(md in c('data','prior')){
 g=m[mask==cl&mode==md]
 y=rbindlist(lapply(seq_len(nrow(g)),function(i){
  f=fread(file.path('clock',g$case[i],'trace.log'),skip='Sample',sep='\t',showProgress=FALSE)
  f=f[Sample>g$steps[i]/5]
  stopifnot(nrow(f)==if(md=='data')8000L else 3200L)
  o=f[['height(original)']]/1e6;u=f[['height(long_unmerged)']]/1e6
  data.table(O=o,U=u,gap=o-u,slower=f$rateOriginal<f$clockRate,half=f$rateOriginal<.5*f$clockRate)
 }))
 stopifnot(nrow(g)==8L)
 t1=d[mask==cl&event=='younger']
 stopifnot(sum(y$gap>0)==t1[[paste0('count_',md)]])
 elig=list(all=rep(TRUE,nrow(y)))
 if(cl=='F27'){
  elig$both_le_192=y$O<=1.92 & y$U<=1.92
  elig$O_ge_187=y$O>=1.87
 }else elig$both_le_270=y$O<=2.70 & y$U<=2.70
 for(scope in names(elig)){
  den=elig[[scope]]
  stopifnot(all(colSums(matrix(den,ncol=8))>0))
  ev=list(younger=y$gap>0,slower=y$slower,both=y$slower & y$gap>0,both_half=y$half & y$gap>0,gap500=y$gap>.5,O_ge_187=y$O>=1.87,U_ge_187=y$U>=1.87)
  for(k in c('O','U','gap')){
   a=y[[k]][den]
   h=as.numeric(HPDinterval(mcmc(a),.95))
   if(scope=='all'){
    s=c0[mask==cl&mode==md&variable==switch(k,O='O_age',U='U_age',gap='O_minus_U_age')]
    stopifnot(nrow(s)==1,abs(s$median-median(a))<1e-8, max(abs(h-c(s$low,s$high)))<1e-8)
   }
   tag=paste(cl,scope,md,k)
   age[[tag]]=data.table(fit=cl,condition=scope,mode=md,variable=k,n=length(a),median=median(a),low=h[1],high=h[2])
   ev[[paste0('below_median_',k)]]=y[[k]]<median(a)
   if(scope=='all' && k!='gap'){
    lim=if(cl=='F27')2.7 else 5.4
    h1=hist(a,breaks=seq(0,lim,length.out=91),plot=FALSE)
    dist[[tag]]=data.table(fit=cl,mode=md,variable=k,mid=h1$mids,n=h1$counts,density=h1$density)
   }
  }
  for(k in names(ev)){
   z=ev[[k]] & den
   est=sum(z)/sum(den);if(est==1||est==0)next
   a=matrix((z-est*den)/mean(den),ncol=8)
   se=mcse_mean(a);rh=rhat(a);ess=ess_bulk(a)
   sets[[paste(cl,scope,md,k)]]=data.table(fit=cl,condition=scope,mode=md,event=k,numerator=sum(z),denominator=sum(den),p=est,mcse=se,rhat=rh,bulk=ess,pass=isTRUE(t1$pass&&se<=.01&&rh<1.01&&ess>=400))
  }
 }
}
fwrite(rbindlist(sets),'joint/sensitivity.tsv',sep='\t')
fwrite(rbindlist(age),'joint/age-ranges.tsv',sep='\t')
fwrite(rbindlist(dist),'joint/both-histograms.tsv',sep='\t')
