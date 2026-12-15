# Work with complete, paired MCMC states. Units are Ma, per billion site-years, and substitutions per Mb.
suppressPackageStartupMessages({library(data.table); library(coda); library(posterior)})
args=commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
p=args[[1]];g=args[[2]];dest=args[[3]]
setDTthreads(1L);options(digits=15)
stopifnot(dir.exists(p),!file.exists(dest))
readt=function(...)fread(file.path(p,...),sep='\t',showProgress=FALSE)
models=readt(paste0('models-',g,'.tsv'));cv=readt('stats',paste0(g,'-convergence.tsv'))
est=readt('stats',paste0(g,'-estimates.tsv'))
key=c('arm','clock','treatment','tree','mask','anchor_years','mode')
stopifnot(all(models$arm=='U'),all(models$clock%chin%c('L','OL')),nrow(models)==nrow(cv)*8L,
 !anyDuplicated(models$case),!anyDuplicated(cv[,..key]),all(cv$chains==8L))
if(g%in%c('ext20','bounds20')){
 q=readt('checks','verified.tsv')
 stopifnot(!anyDuplicated(q$case),setequal(models$case,q$case))
 models[q,design:=i.design,on='case']
}else models[,design:=paste(mask,clock,sep='_')]
stopifnot(all(models[,.(n=.N),by=.(design,mode)]$n==8))
ok=function(x,y,tol=1e-6)all(is.finite(x)&is.finite(y)&abs(x-y)<1e-10+tol*abs(y))
stats=list();events=list();dots=list();bins=list();co=list();individual=list()
for(j in seq_len(nrow(cv))){
 r=cv[j];grp=models[r,on=key,nomatch=0L];e=est[r,on=key,nomatch=0L]
 stopifnot(nrow(grp)==8L,uniqueN(grp$design)==1L,uniqueN(grp$seed)==8L,uniqueN(grp$alignment_sha)==1L,uniqueN(grp$tree_sha)==1L)
 label=grp[1,.(design,arm,clock,mask,tree,treatment,anchor_years,mode,sites=nsites,tips=ntax)]
 cap=if(label$treatment=='twice')5.4 else 2.7
 z=lapply(seq_len(nrow(grp)),function(i){
  m=grp[i];d=file.path(p,'clock',m$case)
  x=fread(file.path(d,'trace.log'),skip='Sample',sep='\t',showProgress=FALSE)
  a=fread(file.path(d,'paths.tsv'),sep='\t',showProgress=FALSE)
  stopifnot(grepl('OK$',readLines(file.path(d,'check.log'))[1]),x$Sample[1]==0L,all(diff(x$Sample)==m$log_every),max(x$Sample)==m$steps,identical(x$Sample,a$Sample),
    ('height(original)'%in%names(x))==(m$anchor_years==0),('rateOriginal'%in%names(x))==(m$clock=='OL'),('height(long_unmerged)'%in%names(x))==(m$treatment!='fixed'))
  a=a[Sample>m$steps/5];x=x[Sample>m$steps/5]
  O=if(m$anchor_years>0)m$anchor_years else x[['height(original)']]
  U=if(m$treatment=='fixed')m$anchor_years else x[['height(long_unmerged)']]
  OR=if(m$clock=='OL')x$rateOriginal else x$clockRate
  stopifnot(nrow(x)==r$kept_each,all(O>=0 & O<=5.4e6),all(U>=0 & U<=cap*1e6),ok(a$O_duration*OR,a$O_distance),ok(a$L_duration*x$rateLong,a$L_distance))
  data.table(seed=m$seed,state=x$Sample,O_age=O/1e6,U_age=U/1e6,bg=x$clockRate*1e9,O_rate=OR*1e9,U_rate=x$rateLong*1e9,O_sub=a$O_distance*1e6,U_sub=a$L_distance*1e6,O_time=a$O_duration/1e6,U_time=a$L_duration/1e6)
 })
 comb=rbindlist(z)
 comb[,':='(O_minus_U_age=O_age-U_age,U_minus_O_sub=U_sub-O_sub,U_minus_O_time=U_time-O_time,U_minus_O_rate=U_rate-O_rate,U_over_O_rate=U_rate/O_rate,O_over_bg=O_rate/bg,U_over_bg=U_rate/bg,O_parent=O_age+O_time,U_parent=U_age+U_time)]
 check=c(O_sub='O_distance',U_sub='L_distance',O_time='O_duration',U_time='L_duration',bg='clockRate',U_rate='rateLong')
 for(a in names(check)){
  sc=if(a%chin%c('bg','U_rate'))1e9 else if(endsWith(a,'time'))1e-6 else 1e6
  stopifnot(ok(median(comb[[a]]),e[variable==check[[a]],median]*sc,1e-8),length(e[variable==check[[a]],median])==1)
 }
 mat=function(x)matrix(x,ncol=8)
 for(v in setdiff(names(comb),c('seed','state'))){
  w=comb[[v]];V=mat(w);h=as.numeric(HPDinterval(mcmc(w),.95));con=all(w==w[1])
  a=b=t=s=NA_real_
  if(!con){a=rhat(V);b=ess_bulk(V);t=ess_tail(V);s=mcse_mean(V)}
  pass=r$pass&&(con||(is.finite(a)&&a<1.01&&b>=400&&t>=400))
  stats[[length(stats)+1L]]=cbind(label,data.table(variable=v,median=median(w),low=h[1],high=h[2],rhat=a,bulk=b,tail=t,mcse=s,constant=con,model_pass=r$pass,pass=pass))
 }
 qs=with(comb,list(younger=U_age<O_age,slower_O=O_rate<bg,slower_U=U_rate<bg,O_half_rate=O_rate<.5*bg,U_rate_gt_O=U_rate>O_rate,U_terminal_longer=U_sub>O_sub,U_time_longer=U_time>O_time,joint=U_age<O_age&O_rate<bg))
 if(label$clock=='L')qs[c('slower_O','O_half_rate','joint')]=NULL
 if(label$treatment=='fixed')qs[c('younger','joint')]=NULL
 for(k in names(qs)){
  y=qs[[k]]+0;Y=mat(y);p0=mean(y);q=range(colMeans(Y));con=p0%in%c(0,1)
  rh=eb=se=NA_real_
  if(!con){rh=rhat(Y);eb=ess_bulk(Y);se=mcse_mean(Y)}
  pass=r$pass&&!con&&is.finite(rh)&&rh<1.01&&eb>=400&&se<=.01
  events[[length(events)+1L]]=cbind(label,data.table(event=k,count=sum(y),n=length(y),probability=p0,mcse=se,min_chain=q[1],max_chain=q[2],rhat=rh,bulk=eb,constant=con,model_pass=r$pass,pass=pass))
 }
 for(u in list(c('U_age','U_rate'),c('U_age','O_rate'),c('U_age','bg'),c('O_age','O_rate'),c('U_age','O_age'),c('O_rate','U_rate'),c('O_time','O_rate'),c('U_time','U_rate'))){
  A=comb[[u[1]]];B=comb[[u[2]]];if(min(sd(A),sd(B))==0)next
  co[[length(co)+1L]]=cbind(label,data.table(x=u[1],y=u[2],spearman=cor(A,B,method='spearman'),model_pass=r$pass))
 }
 if(label$treatment!='fixed'){
  br=seq(0,cap,by=.03);n=hist(comb$U_age,breaks=br,plot=FALSE,include.lowest=TRUE)$counts
  stopifnot(sum(n)==nrow(comb))
  bins[[length(bins)+1L]]=cbind(label,data.table(from=head(br,-1),to=tail(br,-1),n=n,density=n/sum(n)/.03))
 }
 individual[[length(individual)+1L]]=cbind(label,comb[,.(draws=.N,O_sub=median(O_sub),U_sub=median(U_sub),delta=median(U_minus_O_sub),O_rate=median(O_rate),U_rate=median(U_rate),U_age=median(U_age),p_younger=if(label$treatment!='fixed')mean(U_age<O_age)else NA_real_),by=seed])
 if(label$mode=='data'){
  # Deterministic equal count per chain for display only.
  k=unique(round(seq(1,nrow(z[[1]]),length.out=500)))
  dots[[length(dots)+1L]]=cbind(label,comb[((seq_len(.N)-1)%%nrow(z[[1]])+1L)%in%k,.(seed,state,O_age,U_age,bg,O_rate,U_rate,O_sub,U_sub)])
 }
}
E=rbindlist(events);Z=rbindlist(stats);h=setdiff(c(names(label),'event'),'mode')
B=merge(E[mode=='data'],E[mode=='prior'],by=h,suffixes=c('_data','_prior'))
stopifnot(nrow(B)*2L==nrow(E),!anyDuplicated(B[,..h]))
B[,pass:=pass_data & pass_prior]
B[pass==TRUE,odds_multiplier:=(probability_data/(1-probability_data))/(probability_prior/(1-probability_prior))]
D=rbindlist(dots);stopifnot(all(D[,.N,by=design]$N==4000))
dir.create(dest,recursive=TRUE)
save=function(x,s)fwrite(x,file.path(dest,paste0(s,'.tsv')),sep='\t',quote=FALSE,na='NA')
save(E,'event-diagnostics');save(Z,'contrasts');save(B,'prior-posterior');save(rbindlist(co),'dependence');save(rbindlist(bins),'age-histogram');save(D,'joint-display');save(rbindlist(individual),'by-chain')
cat(g,'models',nrow(cv),'failed',sum(!cv$pass),'failed additional contrasts',nrow(Z[model_pass&!pass]),'unresolved events',nrow(E[model_pass&!pass&!constant]),'\n')
print(B[event=='younger',.(design,probability_data,mcse_data,probability_prior,odds_multiplier,pass)])
print(Z[mode=='data'&variable=='U_minus_O_sub',.(design,median,low,high,pass)])
