options(stringsAsFactors=FALSE)
rd<-function(x) read.delim(x,check.names=FALSE,quote="",comment.char="")
ink<-"#202930"; slate<-"#516777"; teal<-"#007B72"; rust<-"#B44725"; blue<-"#36639C"; pale<-"#E3E8EA"; plum<-"#7D4E84"
panel<-function(l) mtext(l,side=3,line=.45,at=par("usr")[1],adj=0,font=2,cex=1.16,col=ink)
style<-function() par(family="sans",col=ink,fg=ink,col.axis=ink,col.lab=ink,las=1,mgp=c(1.95,.5,0),tcl=-.21,cex.axis=.83,cex.lab=.93,bty="l",lend=1)
render<-function(name,fx,w,h){
 cairo_pdf(paste0(name,".pdf"),width=w,height=h,pointsize=10);fx();dev.off()
 ragg::agg_png(paste0(name,".png"),width=w,height=h,units="in",res=165,pointsize=10);fx();dev.off()
}
jitter1<-function(x,y,width=.2){y+width*sin(seq_along(x)*2.39996)}
fig<-function(){
 layout(matrix(c(1,2,3,3),2,byrow=TRUE),heights=c(1,1.08))
 style();par(mar=c(3.9,4.0,1.8,1))
 d<-rd("comparative.tsv")
 k<-c("Alaska / Alaska"=slate,"Alaska / Siberia"=blue,"Arctic / Tibet"=rust,"Tibet / Tibet"=plum)
 x<-d$AB_pct;y<-(d$KapK_A_pct+d$KapK_B_pct)/2
 lim<-range(c(x,y)) + c(-.09,.09)
 plot(x,y,type="n",xlim=lim,ylim=lim, xlab="Modern pair identity (%)",ylab="Mean KapK–modern identity (%)",asp=1,axes=FALSE)
 axis(1,at=seq(97,100,.5));axis(2,at=seq(97,100,.5));box(bty="l");abline(a=0,b=1,col="#AAB6BA",lty=2)
 for(z in names(k)){v<-d$region==z;points(x[v],y[v],pch=21,bg=adjustcolor(k[z],.67),col="white",lwd=.4,cex=.91)}
 legend("bottomright",legend=names(k),pch=16,col=k,cex=.75,bty="n",y.intersp=1.06,x.intersp=.6)
 panel("a")
 par(mar=c(3.9,6.6,1.8,1.4))
 groups<-c("Tibet / Tibet","Alaska / Alaska","Alaska / Siberia","Arctic / Tibet")
 plot(0,type="n",xlim=range(d$delta_mean_pp)+c(-.08,.08),ylim=c(.46,4.54),xlab="Identity difference (percentage points)",ylab="",axes=FALSE)
 axis(1);axis(2,at=1:4,labels=groups,las=1,tick=FALSE);abline(v=0,col="#87959D",lty=2)
 for(i in 1:4){
  v<-d$delta_mean_pp[d$region==groups[i]]
  segments(min(v),i,max(v),i,col=pale,lwd=1.2)
  points(v,if(length(v)>1)jitter1(v,i,.17)else i,pch=21,bg=adjustcolor(k[groups[i]],.68),col="white",cex=.84,lwd=.38)
  segments(median(v),i-.24,median(v),i+.24,lwd=2,col=ink)
 }
 panel("b")
 par(mar=c(3.4,4,1.6,1.5))
 z<-rd("mtr.tsv");z$variable<-as.logical(z$variable);z<-z[order(z$sub,z$pos),];z$j<-seq_len(nrow(z))
 hit<-z$pLDDT>=70&z$nearest_CA<=8&z$PAE_nearest_chain<=10
 plot(0,type="n",axes=FALSE,xlim=c(-185,1422),ylim=c(-.6,6),xlab="Comparable amino acid positions",ylab="",xaxs="i")
 labs<-c("Tibet  TP1","Siberia  CH1","Alaska  A01","Modern panel","Interface")
 for(i in 1:5){
  rect(0,i-.25,nrow(z),i+.25,col=if(i==5)"#ECF0F1"else "#DEEDE9",border=NA)
  v<-switch(i,z$TP1!=z$aa,z$CH1!=z$aa,z$A01!=z$aa,z$variable,hit)
  if(any(v)) segments(z$j[v],i-.25,z$j[v],i+.25,lwd=if(i==5).85 else 1.2,col=if(i==5)blue else rust)
  text(-12,i,labs[i],adj=1,cex=.85)
 }
 for(g in unique(z$sub)){
  r<-range(z$j[z$sub==g]);segments(r[1]-1,.48,r[1]-1,5.29,col="white",lwd=1.4);text(mean(r),5.65,paste0("Mtr",g),cex=.85,font=2)
 }
 points(z$j[hit&z$variable],rep(4.5,sum(hit&z$variable)),pch=25,bg=ink,col=ink,cex=.7)
 axis(1,at=c(1,250,500,750,1000,1250,1421),pos=.42,cex.axis=.81)
 legend("bottom",horiz=TRUE,legend=c("Identical to KapK","Different from KapK","Predicted interchain contact","Variable contact"),pch=c(15,15,15,25),col=c("#B1D7CF",rust,blue,ink),pt.bg=ink,cex=.76,bty="n",x.intersp=1.5,y.intersp=.8)
 panel("c")
}
supp<-function(){
 layout(matrix(c(1,2,3,4),2,byrow=TRUE),heights=c(1,1.08))
 style();par(mar=c(3.5,3.8,2,1.5))
 u<-subset(rd("umap.tsv"),seed==17)
 x<-u$x;y<-u$y;plot(x,y,xlim=c(-24,23),ylim=c(-31,17),axes=FALSE,xlab="UMAP 1",ylab="UMAP 2",type="n");axis(1);axis(2);box(bty="l")
 points(x,y,pch=21,cex=1.05,col="white",lwd=.55,bg=ifelse(u$protein=="TyrRS",plum,ifelse(u$protein=="MCM",rust,teal)))
 for(n in c("TyrRS","MCM","MtrA","MtrH")){
  sel<-u$protein==n;text(mean(x[sel]),max(y[sel])+2.4,n,font=2,cex=.86)
 }
 text(-5,5.9,"MtrB–F",cex=.86,font=2)
 panel("a")
 d<-subset(rd("procrustes.tsv"),method=="SAE")
 par(mar=c(3.5,5.4,2,1.4))
 labels<-rev(unique(d$protein))
 plot(0,type="n",xlim=c(-.05,.73),ylim=c(.7,12.1),xlab="Procrustes correlation",ylab="",axes=FALSE)
 axis(1);axis(2,at=1:10,labels=labels,tick=FALSE);abline(h=1:10,col=pale)
 for(i in 1:2){z<-d[d$test==c("region","Barrow incubation")[i],]; points(z$r,match(z$protein,labels)+c(.12,-.12)[i],pch=c(16,17)[i],col=c(teal,plum)[i],cex=.87)}
 legend("topleft",legend=c("Region","Incubation in Barrow"),pch=c(16,17),col=c(teal,plum),cex=.76,bty="n",horiz=TRUE,x.intersp=.6)
 panel("b")
 par(mar=c(3.5,4.2,2,1.1))
 t<-rd("nonadditivity.tsv")
 z<-aggregate(cosine~pair+scope,t,mean)
 a<-z$cosine[z$scope=="changed"];b<-z$cosine[z$scope=="unchanged"]
 plot(0,xlim=c(.5,2.5),ylim=c(min(c(a,b))-.05,1.06),axes=FALSE,xlab="",ylab="Joint vs additive response (cosine)",type="n")
 axis(1,at=1:2,labels=c("Changed residues","Other residues"),tick=FALSE);axis(2)
 segments(1,a,2,b,col="#B5C4CA");points(rep(1,length(a)),a,pch=16,col=adjustcolor(teal,.52),cex=.8);points(rep(2,length(b)),b,pch=16,col=adjustcolor(plum,.6),cex=.8)
 segments(c(.85,1.85),c(median(a),median(b)),c(1.15,2.15),c(median(a),median(b)),lwd=2,col=ink)
 panel("c")
 par(mar=c(3.5,5.1,2,1.8))
 z<-rd("interface-tests.tsv")
 z<-z[match(c("source","non_Tibet","local30","exposure","main","heavy_5_majority","heavy_4_majority"),z$analysis),]
 plot(0,xlim=c(0,14),ylim=c(.4,8.5),type="n",axes=FALSE,ylab="",xlab="Variable positions at predicted contacts")
 axis(1);axis(2,at=1:7,labels=c("Source only","No Tibet","Local blocks","Exposure","Cα   8 Å","Heavy   5 Å","Heavy   4 Å"),tick=FALSE)
 segments(z$observed,1:7,z$expected,1:7,col="#B5C4CA",lwd=1.6)
 points(z$expected,1:7,col=slate,pch=1);points(z$observed,1:7,col=teal,pch=16)
 legend("topleft",legend=c("Observed","Expected"),pch=c(16,1),col=c(teal,slate),cex=.8,horiz=TRUE,bty="n")
 panel("d")
}
render("genome-and-interfaces",fig,8.3,6.6)
render("protein-ordination",supp,8.3,6.6)
