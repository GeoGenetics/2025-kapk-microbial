#!/usr/bin/env Rscript
# Rscript plot-section5.R [selection directory]
args <- commandArgs(TRUE)
if(length(args)) setwd(args[1])
tab <- function(n) read.delim(file.path("tables",paste0(n,".tsv")),check.names=FALSE)
libs <- c("119_50","S13","S16","S17")
profile <- do.call(rbind,lapply(libs,tab))
profile$bin <- ifelse(profile$library=="119_50","bin_32","bin_93")
profile$end <- sub(".*_","",profile$stream_end)
term <- aggregate(cbind(hits,opp)~bin+end+position,profile,sum)
term$pct <- 100*term$hits/term$opp
stopifnot(nrow(term)==60,all(term$position %in% 1:15))
clock <- subset(tab("dating"),mode=="data")
clock <- clock[match(c("L","OL","F27","F54"),clock$model),]
modern <- subset(tab("modern-pairs"),panel=="full17")
stopifnot(nrow(modern)==136)
pairs <- subset(modern,abs(modern_4d-kapk_4d)<=.25*kapk_4d)
pairs$sediment <- 1000*pairs$kapk_aa/pairs$codons
pairs$modern <- 1000*pairs$modern_aa/pairs$codons
stopifnot(nrow(pairs)==34,sum(pairs$sediment<pairs$modern)==31,
          sum(pairs$sediment==pairs$modern)==1,
          length(unique(c(pairs$modern1,pairs$modern2)))==11)
edges <- tab("edges")
links <- do.call(rbind,lapply(libs,function(id){
  d <- subset(edges,sample==id)
  d <- d[order(d$pos1),]
  stopifnot(nrow(d)==47,all(d$pos2[-47]==d$pos1[-1]))
  rbind(d$main,d$alt)
}))
z <- tab("DNA-links")
stopifnot(all(apply(links,1,min)==z$min_support),all(apply(links,1,median)==z$median_support))
eco <- tab("ecology")
stopifnot(nrow(eco)==12,all(table(eco$soil,eco$time)==2),
          max(abs(eco$multi/eco$spots*1e6-eco$ppm_multi))<1e-8,
          sum(eco$multi[eco$soil=="WS"])==75,sum(eco$multi[eco$soil=="Tuss"])==2)
ink <- "#17384C"; blue <- "#266CAA"; orange <- "#CF641C"; grey <- "#637786"
colours <- c(blue,orange); habitats <- c(WS="#00766E",Tuss="#775296")
title.panel <- function(k,t) mtext(paste(k,"  ",t),side=3,line=1,font=2,adj=0,col=ink,cex=.91)
render <- function(){
  par(mfrow=c(3,2),mar=c(4.3,4.7,3.2,1.3),mgp=c(2.6,.7,0),bty="l",
      fg=grey,col.axis=ink,col.lab=ink,las=1,cex=.79,tcl=-.24)
  plot(NA,xlim=c(1,15),ylim=c(0,40),xlab="Position from fragment end",ylab="Terminal substitutions (%)")
  title.panel("a","Terminal damage in assigned reads")
  for(j in 1:2) for(k in 1:2){
    d <- term[term$bin==c("bin_32","bin_93")[j] & term$end==c("5","3")[k],]
    lines(d$position,d$pct,col=colours[j],lty=k,lwd=1.8)
  }
  legend("topright",legend=c("bin_32  5' C to T","bin_32  3' G to A","bin_93  5' C to T","bin_93  3' G to A"),
         lty=c(1,2),col=rep(colours,each=2),lwd=1.8,bty="n",cex=.83)
  par(mar=c(4.3,6.6,3.2,1.3))
  plot(NA,xlim=c(-3,3.5),ylim=c(.5,4.5),yaxt="n",ylab="",xlab="Age of bin_32 minus age of bin_93 (Ma)")
  title.panel("b","Conditional age difference")
  axis(2,at=4:1,labels=c("Shared","Separate","Free 2.7","Free 5.4"),tick=FALSE)
  abline(v=0,lty=3,col=grey)
  segments(clock$low_gap,4:1,clock$high_gap,4:1,lwd=2,col="#817AA5")
  points(clock$age_gap,4:1,pch=21,bg=ink,col=ink)
  par(mar=c(4.3,4.7,3.2,1.3))
  plot(NA,xlim=c(.7,2.3),ylim=c(0,max(pairs$sediment,pairs$modern)*1.14),
       xlab="",ylab="Amino-acid differences per 1,000 codons",xaxt="n")
  title.panel("c","Matched coding comparisons")
  segments(1,pairs$sediment,2,pairs$modern,col=ifelse(pairs$sediment>pairs$modern,orange,"#9AAAB877"))
  for(j in 1:2){
    x <- list(pairs$sediment,pairs$modern)[[j]]
    points(rep(j,length(x)),x,pch=16,cex=.65,col=c(blue,grey)[j])
    segments(j-.12,median(x),j+.12,median(x),col=ink,lwd=2.2)
  }
  axis(1,1:2,c("Sediment pair","Modern pairs"),tick=FALSE)
  legend("topleft","34 matched pairs",bty="n",cex=.89)
  par(mar=c(4.3,6.6,3.2,1.3))
  pal <- colorRampPalette(c("#EAF3F4","#59ADA4","#00536B"))(100)
  image(1:47,1:8,t(log10(links[8:1,])),col=pal,axes=FALSE,xlab="",ylab="",xaxs="i",yaxs="i")
  title.panel("d","Local DNA patterns")
  axis(1,at=c(1,10,20,30,40,47))
  axis(2,at=8:1,labels=paste(rep(libs,each=2),c("A","B")),tick=FALSE,cex.axis=.9)
  abline(h=c(2.5,4.5,6.5),col="white",lwd=2)
  mtext("Adjacent marker pair",1,2)
  mtext(sprintf("Footprints per link, log scale (%d to %d)",min(links),max(links)),1,3.1,cex=.7)
  par(mar=c(4.3,4.7,3.2,1.3))
  for(k in 1:2) {
    y <- if(k==1)eco$ppm_multi else eco$mcrA_TPM
    lab <- if(k==1)"Marker pairs per million pairs" else "Community mcrA (TPM, log scale)"
    plot(NA,xlim=c(.6,2.4),ylim=if(k==1)c(-.05,1) else c(12,4200),xaxt="n",
         log=if(k==1)"" else "y",ylab=lab,xlab="")
    title.panel(c("e","f")[k],c("Related RNA in Alaskan tundra","Methanogenesis transcripts")[k])
    axis(1,1:2,c("Wet sedge","Tussock"),tick=FALSE)
    for(j in 1:2){
      use <- eco$soil==names(habitats)[j]
      tt <- match(eco$time[use],c("T0","T4","T24"))
      xx <- j+(tt-2)*.12+ifelse(duplicated(tt),.028,-.028)
      points(xx,y[use],pch=c(16,17,15)[tt],col=habitats[j],cex=1.05)
      segments(j-.19,median(y[use]),j+.19,median(y[use]),lwd=2,col=ink)
    }
    legend("topright",legend=c("0 h","4 h","24 h"),pch=c(16,17,15),col=grey,cex=.8,bty="n")
  }
}
pdf("figures/Figure-7-R.pdf",width=9,height=11,useDingbats=FALSE)
render()
invisible(dev.off())
message("Figure 7 regenerated from checked position, clock, codon, link and RNA tables.")
