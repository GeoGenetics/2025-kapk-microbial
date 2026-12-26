#!/usr/bin/env Rscript
# Input files come from RECRUIT and the validated native U assembly.
hits <- read.delim("candidates.tsv",check.names=FALSE)
z <- subset(hits,status=="review")
s <- read.delim("summary.tsv")
g <- read.delim("regions.tsv")
fa <- readLines("candidates.fa")
i <- seq_along(fa)
hd <- i[startsWith(fa,">")]
stopifnot(nrow(z)>0,length(fa)==2*nrow(z),all(hd==seq(1,length(fa),2)),
          identical(substring(fa[hd],2),z$contig),!anyDuplicated(z$contig),
          all(nchar(fa[hd+1])==z$bp),all(z$assignment==ifelse(z$bp<1001,"below_cutoff","unbinned")),
          all(z$called_pairs>=.8*z$bp),all(z$unique_new>=200),all(z$identity_pct>=90),
          s$review_contigs[1]==nrow(z),s$review_bp[1]==sum(z$bp),
          sum(g$review_union)==s$review_union[1],sum(g$native_union)==s$native_union[1])
labels <- c("below_cutoff","unbinned")
native <- readLines("U.assembly.fa")
starts <- which(startsWith(native,">"))
ids <- sub(" .*","",substring(native[starts],2))
lens <- vapply(seq_along(starts),function(j){
 end <- if(j==length(starts))length(native) else starts[j+1]-1
 sum(nchar(native[(starts[j]+1):end]))
},integer(1))
stopifnot(length(ids)==489,sum(lens)==866507,!anyDuplicated(c(ids,z$contig)))
provenance <- data.frame(contig=c(ids,z$contig),bp=c(lens,z$bp),
                         source=c(rep("bin_93",length(ids)),z$assignment))
write.table(provenance,"provenance.tsv",sep="\t",quote=FALSE,row.names=FALSE)
writeLines(c(native,fa),"KapK-Long-pool.exploratory.fa")
print(c(contigs=nrow(provenance),bases=sum(provenance$bp)))
cairo_pdf("Recruitment.pdf",width=183/25.4,height=89/25.4,pointsize=7,family="sans")
par(mfrow=c(1,2),mar=c(4.4,4.2,3.8,1),mgp=c(2.15,.62,0),bty="l",las=1,tcl=-.23)
cl <- "#347A8D"
edges <- seq(floor(log2(min(provenance$bp))),ceiling(log2(max(provenance$bp))))
counts <- hist(log2(provenance$bp),breaks=edges,plot=FALSE,right=FALSE)$counts
plot(NA,xlim=range(edges),ylim=c(0,max(counts)*1.12),xaxs="i",yaxs="i",
     xlab="Contig length (kb, log scale)",ylab="Contigs",xaxt="n")
ticks <- 2^(seq(-1,6))
axis(1,at=log2(ticks*1000),labels=format(ticks,trim=TRUE))
rect(edges[-length(edges)],0,edges[-1],counts,col=cl,border="white",lwd=.55)
title("A    KapK Long pool with recruitment",adj=0,cex.main=1.2,line=1.6)
title(sprintf("%s contigs, %.3f Mb of assembled sequence",format(nrow(provenance),big.mark=","),sum(provenance$bp)/1e6),adj=0,line=.4,font.main=1,cex.main=1)
par(mar=c(4.4,3.6,3.8,1))
values <- 100*(s$native_union+s$review_union)/s$callable_reference
plot(NA,xlim=c(0,100),ylim=c(.45,3.55),xaxs="i",yaxs="i",xlab="Callable 119_50 positions covered (%)",ylab="",yaxt="n")
axis(2,at=3:1,labels=paste0(s$min_identity,"%"),tick=FALSE)
for(j in 1:3){
 y <- 4-j
 rect(0,y-.32,values[j],y+.32,col=cl,border=NA)
 text(values[j]+2,y,sprintf("%.1f%%",values[j]),adj=c(0,.5))
}
title("B    Overlap with KapK 119_50",adj=0,cex.main=1.2,line=1.6)
title("Recruitment repeated at each minimum identity",adj=0,line=.4,font.main=1,cex.main=1)
invisible(dev.off())
