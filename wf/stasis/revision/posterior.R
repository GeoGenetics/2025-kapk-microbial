suppressPackageStartupMessages(library(posterior))
suppressPackageStartupMessages(library(coda))
args=commandArgs(trailingOnly=TRUE)
setwd(Sys.getenv('D'))
group=args[1];m=read.delim(paste0("models-",group,".tsv"),check.names=FALSE)
# Input manifest is the only run selector. Read the verified trees and traces in lockstep.
prefix=file.path("stats",paste0(group,"-"))
stopifnot(length(unique(m$case))==nrow(m))
load.chain=function(row) {
 path=file.path('clock',row$case)
 x=read.table(file.path(path,'trace.log'),header=TRUE,check.names=FALSE,comment.char='#',sep='\t',quote='')
 y=read.delim(file.path(path,'paths.tsv'),check.names=FALSE)
 stopifnot(identical(x$Sample,y$Sample),all(diff(x$Sample)==row$log_every),max(x$Sample)==row$steps,min(x$Sample)==0,grepl("OK",readLines(file.path(path,'check.log'))[1]))
 z=cbind(x,y[,-1])
 z=z[z$Sample>.20*row$steps,,drop=FALSE]
 names(z)=gsub("height\\(long_[a-z]+\\)","ageL",names(z))
 names(z)=gsub("height\\(short_merged\\)","ageS",names(z))
 if("height(original)"%in%names(z))z$ageO=z[["height(original)"]]
 if(all(c('ageS','ageL')%in%names(z))) z$S_minus_L=z$ageS-z$ageL
 if('rateShort'%in%names(z))z$S_bg=z$rateShort/z$clockRate
 if('rateOriginal'%in%names(z))z$O_bg=z$rateOriginal/z$clockRate
 if('rateLong'%in%names(z))z$L_bg=z$rateLong/z$clockRate
 if(all(c('rateLong','rateShort')%in%names(z)))z$L_S=z$rateLong/z$rateShort
 if(all(c('rateLong','rateOriginal')%in%names(z)))z$L_O=z$rateLong/z$rateOriginal
 z
}
summ=function(z){
 v=as.numeric(z);stopifnot(all(is.finite(v)))
 h=HPDinterval(mcmc(v),prob=.95)
 c(median=median(v),HPD_low=h[1],HPD_high=h[2],q025=as.numeric(quantile(v,.025)),q975=as.numeric(quantile(v,.975)),mean=mean(v),
   rhat=posterior::rhat(z),bulk=posterior::ess_bulk(z),tail=posterior::ess_tail(z),mcse=posterior::mcse_mean(z))
}
qual=function(v){with(v,is.finite(rhat)&rhat<1.01&bulk>=400&tail>=400)}
keys=c('arm','clock','treatment','tree','mask','anchor_years','mode')
tab=list();gates=list();probs=list();seeds=list();corr=list()
for(ii in split(seq_len(nrow(m)),do.call(paste,c(unname(as.list(m[keys])),sep='-')))){
 rows=m[ii,];stopifnot(length(unique(rows$seed))==length(ii),length(ii)>=2)
 k=rows[1,keys,drop=FALSE]
 chains=lapply(seq_len(nrow(rows)),function(j) load.chain(rows[j,]))
 names(chains)=rows$case
 measures=intersect(c('posterior','likelihood','prior','Tree.height','Tree.treeLength','clockRate','kappa','gammaShape','popSize','Coalescent',
 'rateOriginal','rateShort','rateLong','ageL','ageS','ageO','S_minus_L','O_bg','S_bg','L_bg','L_S','L_O','O_duration','S_duration','L_duration','O_distance','S_distance','L_distance'),names(chains[[1]]))
 if(rows$mode[1]=='prior')measures=setdiff(measures,'likelihood')
 measures=measures[sapply(measures,function(p)all(is.finite(chains[[1]][[p]])))]
 mats=lapply(setNames(measures,measures),function(v) do.call(cbind,lapply(chains,"[[",v)))
 r=as.data.frame(do.call(rbind,lapply(mats,summ)))
 r$diagnostic_pass=qual(r)
 r$variable=rownames(r);rownames(r)=NULL
 tab[[length(tab)+1]]=cbind(k[rep(1,nrow(r)),],r)
 bad=r$variable[!r$diagnostic_pass]
 gt=data.frame(k,chains=length(ii),kept_each=nrow(chains[[1]]),max_rhat=max(r$rhat),min_bulk=min(r$bulk),min_tail=min(r$tail),pass=length(bad)==0,failed=paste(bad,collapse=','))
 gates[[length(gates)+1]]=gt
 for(v in intersect(names(mats),c('S_minus_L','S_bg','O_bg','L_bg','L_S','L_O','ageL','ageS','ageO'))){
  bounds=switch(v,'S_minus_L'=0,'ageL'=c(416000,1000000,1870000,1920000),'ageS'=c(416000,1000000,1870000,1920000),'ageO'=c(416000,1000000,1870000,1920000,2700000),'L_S'=1,'L_O'=1,c(.5,.8,1))
  for(b in bounds){
   eq=if(v=='S_minus_L')'>' else '<'
   q=if(eq=='>')1*(mats[[v]]>b) else 1*(mats[[v]]<b)
   se=if(length(unique(as.numeric(q)))>1)posterior::mcse_mean(q) else NA_real_
   probs[[length(probs)+1]]=data.frame(k,variable=v,direction=eq,threshold=b,probability=mean(q),mcse=se,min_chain=min(colMeans(q)),max_chain=max(colMeans(q)),model_pass=gt$pass,pass=gt$pass&&is.finite(se)&&se<=.01)
  }
 }
 for(v in intersect(c('S_minus_L','ageL','ageS','ageO','clockRate','rateShort','rateLong','rateOriginal','S_bg','L_bg','O_bg','likelihood','Tree.height'),names(mats))){
  seeds[[length(seeds)+1]]=data.frame(case=rows$case,seed=rows$seed,variable=v,median=apply(mats[[v]],2,median),mean=colMeans(mats[[v]]))
 }
 for(pair in list(c('ageL','rateLong'),c('ageS','rateShort'),c('S_minus_L','L_S'),c('ageL','clockRate'),c('Tree.height','clockRate'))){
  if(all(pair%in%names(mats)))corr[[length(corr)+1]]=data.frame(k,a=pair[1],b=pair[2],spearman=cor(c(mats[[pair[1]]]),c(mats[[pair[2]]]),method='spearman'))
 }
}
save.tab=function(x,n)write.table(do.call(rbind,x),paste0(prefix,n,'.tsv'),sep='\t',quote=FALSE,row.names=FALSE,na="NA")
save.tab(tab,'estimates');save.tab(gates,'convergence');save.tab(probs,'probabilities');save.tab(seeds,'chains');save.tab(corr,'correlation')
print(with(do.call(rbind,gates),table(mode,pass)))
writeLines(capture.output(sessionInfo()),paste0(prefix,'R-session.txt'))
