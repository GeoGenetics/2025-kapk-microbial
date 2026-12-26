# All pairs on the displayed ingroup. Rebuild identities from the counts, using both directions.
q=rdA('QC.tsv')
d=rdA('directions.tsv')
pairsC=rdA('reciprocal.tsv')
labsC=tax$tip;nC=length(labsC)
stopifnot(nC==21, !anyDuplicated(q$tip),identical(tax$sequence_sha256,q$sha256[match(labsC,q$tip)]))
d=d[d$q%in%labsC & d$r%in%labsC,]
p=pairsC[pairsC$a%in%labsC & pairsC$b%in%labsC,]
dt=function(x,y)paste(x,y,sep='/')
stopifnot(nrow(d)==420,nrow(p)==210,!anyDuplicated(dt(d$q,d$r)),all(d$q!=d$r),all(d$callable>0),all(d$diff>=0))
dirId=100*(1-d$diff/d$callable)
stopifnot(max(abs(dirId-d$identity))<1e-10)
r=match(dt(d$r,d$q),dt(d$q,d$r))
idC=(dirId+dirId[r])/2
ix=match(dt(p$a,p$b),dt(d$q,d$r))
spanC=(d$span_query+d$span_ref[r])/2
stopifnot(!anyNA(r),max(abs(idC[ix]-p$NUCmer_identity))<1e-9,max(abs(spanC[ix]-p$span_a))<1e-9,max(abs(spanC[r[ix]]-p$span_b))<1e-9)
matC=matrix(NA_real_,nC,nC,dimnames=list(labsC,labsC))
matC[cbind(d$q,d$r)]=idC
chkC=rdA('identity_ordered.tsv')
stopifnot(isSymmetric(matC),sum(is.na(matC))==21,identical(chkC$tip[1:21],labsC),max(abs(as.matrix(chkC[1:21,labsC])-matC),na.rm=TRUE)<1e-9)
knotsC=c(96.8,97.6,98.4,98.9,99.25,99.5,99.7)
rampC=grDevices::colorRamp(c('#FAF8EF','#E5E3D8','#C9CFC9','#9AAEB4','#5C8093','#355575','#1B2842'),space='Lab')
heatC=function(v){
 stopifnot(all(is.finite(v)),all(v>=min(knotsC)),all(v<=max(knotsC)))
 grDevices::rgb(rampC(approx(knotsC,seq(0,1,length.out=length(knotsC)),v)$y),maxColorValue=255)
}
cellC=data.frame(row=d$q,column=d$r,reciprocal_identity=idC,row_span=spanC,column_span=spanC[r],row_query_bp=d$callable,row_query_diff=d$diff,reverse_bp=d$callable[r],reverse_diff=d$diff[r],fill=heatC(idC))


panelC=function(){
 st=12.52; xx=function(i)920+(i-1)*st;yy=function(i)1377-(i-1)*st
 x=xx(match(d$r,labsC));y=yy(match(d$q,labsC));hw=(st-.44)/2
 rect(x-hw,y-hw,x+hw,y+hw,col=cellC$fill,border=NA)
 for(k in seq_len(nC)){
 text(908,yy(k),labsC[k],adj=c(1,.5),cex=.78,col=tax$co[k],font=2)
 text(xx(k),1389,labsC[k],adj=c(0,.5),cex=.78,col=tax$co[k],font=2,srt=90)
 }
 for(k in c(2.5,19.5)){
 segments(xx(k),yy(21)-st/2,xx(k),yy(1)+st/2,col='white',lwd=1.23)
 segments(xx(1)-st/2,yy(k),xx(21)+st/2,yy(k),col='white',lwd=1.23)
 }
 for(k in c(20,21))rect(xx(k)-hw,yy(41-k)-hw,xx(k)+hw,yy(41-k)+hw,border='#B54523',lwd=1.16)
 at=function(t)914+(t-96.8)/2.9*262
 v=seq(96.8,99.7,length.out=263)[1:262]
 rect(at(v),1098,at(v)+1.2,1108,border=NA,col=heatC(v))
 ticks=seq(97,99.5,.5)
 segments(at(ticks),1098,at(ticks),1094,col='#252728',lwd=.55)
 text(at(ticks),1083,as.character(ticks),cex=.81)
 text(1044,1057,'Pairwise nucleotide identity (%)',cex=.85)
}
