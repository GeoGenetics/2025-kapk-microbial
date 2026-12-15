#!/usr/bin/env Rscript
# Run in the directory containing inputs/ and counts.tsv.
read <- function(n) read.delim(paste0("inputs/",n,".tsv"),check.names=FALSE)
d <- read("differences")
d <- d[order(d$joint_column),]
m <- read("markers-polished")
a <- subset(read("base-audit"),type!="extra")
libs <- c("119_50","S13","S16","S17")
links <- subset(read("edges"),sample %in% libs)
q <- read.delim("counts.tsv")
eco <- read("ecology")
ex <- read("exact")
tract <- read("tract")
raw <- read("bam-check")
pair <- read.delim("inputs/checkpair.tsv",header=FALSE)
stopifnot(nrow(d)==318,!anyDuplicated(d$joint_column),sum(d$both53)==130,
          sum(d$distinct_samples)==81,sum(d$transversion)==119,
          sum(d$transversion*d$both53)==53,
          !any(d$contig32=="k141_72789" & d$position32>=19117 & d$position32<=19453),
          all(d$distinct_samples<=d$both53),sum(m$long_unmerged=="N")==2,
          all(m$long_unmerged=="N" | m$long_unmerged==m[["119_50_short"]]),
          nrow(m)==48,all(m$Opos==a$main_pos),nrow(links)==188,
          min(links$main)>=5,min(links$alt)>=5,all(table(links$sample)==47),
          nrow(raw)==4,all(abs(raw$TLEN)==417),all(raw$cigar=="101M"),
          all(raw$contig=="k119_180625"),all(pair$V7==pair$V8),
          pair$V2[2]-pair$V3[1]-1==215,all(pair$V9>=37))
seen <- as.integer(unlist(strsplit(pair$V10[1:2],",")))
stopifnot(identical(seen,c(1:5,37:48)))
hits <- subset(tract,target=="alternative" & exact==330 & aligned_callable==330 & gap_columns==0)
stopifnot(nrow(subset(tract,target=="main" & aligned_callable==335 & exact==335 & gap_columns==0))==0,
          max(subset(tract,target=="main" & aligned_callable==335 & gap_columns==0)$exact)==331,
          nrow(hits)==35,setequal(hits$reference,ex$reference),sum(ex$sample=="-")==13,
          length(unique(ex$sample[ex$sample!="-"]))==16,all(ex$pattern=="alternative"))
rr <- merge(eco,q,by="run")
stopifnot(nrow(rr)==36,all(table(rr$path,rr$soil)==6),all(q$two[q$path=="mixed"]==0))
counts <- function(run,k,which="with_tv") q[q$run==run & q$path==k,which]
dna <- c(counts("Chersky","A"),counts("Chersky","B"))
stopifnot(identical(dna,c(84L,36L)))
eco <- eco[order(match(eco$soil,c("WS","Tuss")),match(eco$time,c("T0","T4","T24")),eco$run),]
mat <- sapply(c("A","B"),function(k) vapply(eco$run,counts,integer(1),k=k))
stopifnot(all(colSums(mat[1:6,])==c(11,61)),all(colSums(mat[7:12,])==c(0,2)),
          all(colSums(mat[1:6,]>0)==c(2,6)),all(colSums(mat[7:12,]>0)==c(0,1)))
write.table(cbind(eco[,c("run","soil","time","rep","spots")],mat),
            "RNA-counts.tsv",quote=FALSE,sep="\t",row.names=FALSE)

ink <- "#182C3B"; grey <- "#536571"; faint <- "#E6EBED"; pale <- "#F3F6F7"
A <- "#2F6096"; B <- "#B54A20"; sea <- "#006D66"; tint <- "#88C4B5"
cols <- c(A,B)
init <- function(height) {
 par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",xpd=NA)
 plot.new();plot.window(c(0,183),c(height,0))
}
t <- function(x,y,s,size=7,col=ink,align=0,font=1,...)text(x,y,s,adj=c(align,.5),cex=size/10,col=col,font=font,...)
l <- function(x,y,u,v,col=faint,w=.75,...)segments(x,y,u,v,col=col,lwd=w,...)
r <- function(x,y,u,v,col)rect(x,y,u,v,col=col,border=NA)
dot <- function(x,y,col,scale=.48,pch=16)points(x,y,pch=pch,col=col,cex=scale)
headp <- function(x,y,id,title){t(x,y,id,9,font=2);t(x+5,y,title,8,font=2)}
draw <- function(){
 init(202)
 headp(1,4,"a","Which sediment genome differences recur among 53 modern genomes?")
 t(181,4,"318 differences across 293,676 shared sites",6.9,grey,1)
 i <- seq_len(nrow(d))
 xx <- 2+(i-.5)*179/318
 g <- ifelse(d$distinct_samples==1,sea,ifelse(d$both53==1,tint,"#CBD3D9"))
 r(xx-.237,10,xx+.237,17,g)
 tv <- d$transversion==1
 r(xx[tv]-.237,17.8,xx[tv]+.237,19.5,g[tv])
 t(2,8,"Sites in alignment order",6.2,grey)
 t(181,8,"Lower row shows transversions",6.2,grey,1)
 for(j in 1:3){
   x <- c(2,68,124)[j];r(x,22,x+2.6,24.6,c(sea,tint,"#CBD3D9")[j])
   t(x+4,23.3,c("81  Both bases in distinct samples","49  Both, sample support limited","188  One or neither observed")[j],6.65)
 }
 l(1,28,182,28)
 headp(1,33,"b","A second sequence at the tyrS–aIF1A locus")
 t(181,33,"48 markers in genomic order",6.9,grey,1)
 x <- 41+(1:48-.5)*139/48; half <- 139/96
 for(j in 1:3) {
   w <- which(m$feature==c("TyrRS","intergenic","aIF1A")[j])
   x0 <- min(x[w])-half;x1 <- max(x[w])+half
   r(x0,37,x1,42,c("#D8E6EF","#F1F1EB","#E0E2F2")[j])
   t((x0+x1)/2,39.5,c("tyrS  ·  18","Intergenic  ·  17","aIF1A  ·  13")[j],6.9,ink,.5,if(j==2)1 else 3)
 }
 for(j in 1:3){
   y <- 45+5.25*(j-1); k <- m[[3+j]]
   t(2,y,c("A   119_50, bin_32","B   119_50, unbinned","Long, outside bin_93")[j],6.9,c(A,B,ink)[j],0,if(j==3)1 else 2)
   r(x-1.29,y-2.1,x+1.29,y+2.1,ifelse(k=="N",faint,if(j==1)"#E3EDF7" else "#F9E8DD"))
   t(x,y,ifelse(k=="N","–",k),6.2,ifelse(k=="N",grey,if(j==1)A else B),.5,2)
 }
 t(2,61.4,"S13 paired fragment",6.9,font=2)
 l(x[5],61.5,x[37],61.5,grey,.75,lty=3)
 r(x[seen]-1.27,60.1,x[seen]+1.27,62.8,B)
 r(76,59,126,64,"white")
 t(101,61.4,"215 bp unsequenced",6.7,grey,.5)
 t(41,66.1,"5 markers",6.4,B)
 t(180,66.1,"12 markers",6.4,B,1)
 t(2,66.1,"417 bp insert",6.5,grey)
 headp(1,73,"c","Both patterns are supported across all 47 neighbouring marker pairs")
 t(181,73,"Read footprints per link, log₁₀(n + 1)",6.7,grey,1)
 for(j in 1:4){
    x0 <- 14+42.5*(j-1); dat <- subset(links,sample==libs[j]);dat <- dat[order(dat$pos1),]
    stopifnot(all(dat$pos1==m$Opos[1:47]),all(dat$pos2==m$Opos[2:48]))
    z <- seq(x0,x0+38,length.out=47);Y <- function(v)101-21*log10(v+1)/log10(161)
    t(x0+19,78,libs[j],7,ink,.5,2)
    for(v in c(0,5,20,100)){l(x0,Y(v),x0+38,Y(v));if(j==1)t(11.9,Y(v),v,6.1,grey,1)}
    for(k in 3:1)lines(z,Y(list(dat$main,dat$alt,dat$main_alt+dat$alt_main)[[k]]),col=c(A,B,"#9DA8AF")[k],lwd=.9)
    t(z[c(1,24,47)],104,c(1,24,47),6.1,grey,.5)
 }
 for(j in 1:3){x0<-c(17,55,94)[j];l(x0,108.7,x0+5,108.7,c(A,B,"#9DA8AF")[j],1.7)
   t(x0+7,108.7,c("Pattern A","Pattern B","Mixed links")[j],6.5)}
 t(181,108.7,"Link index 1–47",6.4,grey,1)
 l(1,113,182,113)
 headp(1,118,"d","Modern soil DNA")
 headp(87,118,"e","Modern Alaskan RNA")
 t(2,124,"Chersky, Siberia   /   SRR10489834",7.1,font=2)
 t(2,129,"Pairs with two or more shared markers",6.7,grey)
 for(j in 1:2){
    y <- 136+(j-1)*7
    t(2,y,c("A-like","B-like")[j],7,cols[j],0,2)
    r(16,y-1.9,16+dna[j]*.58,y+1.9,cols[j])
    t(18+dna[j]*.58,y,dna[j],7,cols[j],0,2)
 }
 t(2,152,"Modern genome matches",7.1,font=2)
 t(2,158,"Sequence",6.5,grey);t(43,158,"Best match",6.5,grey,1);t(79,158,"Exact entries",6.5,grey,1)
 l(2,161,79,161)
 for(j in 1:2){
   y <- 166+7*(j-1)
   t(2,y,c("A","B")[j],7,cols[j],0,2);t(43,y,c("331 / 335","330 / 330")[j],7,ink,1)
   t(79,y,c("0","35")[j],7,ink,1,2)
 }
 l(2,177,79,177)
 t(2,182,"16 identified BioSamples with an exact B match",6.6,ink)
 t(2,187,"Alaska, Chersky and the Tibetan Plateau",6.5,grey)
 l(83,122,83,189)
 t(88,124,"Time",6.5,grey); t(109,124,"Wet sedge",7,font=2);t(149,124,"Tussock",7,font=2)
 for(j in 1:2)for(k in 1:2){
    xx <- 110+(j-1)*40+(k-1)*17
    t(xx+5,129,c("A-like","B-like")[k],6.6,cols[k],.5,2)
    vals <- mat[(1:6)+(j-1)*6,k]
    for(i in 1:6){
      y <- 135+(i-1)*7;v <- vals[i]
      colour <- grDevices::colorRampPalette(c("#FFFFFF",cols[k]))(21)[v+1]
      r(xx-2.8,y-3.1,xx+12.8,y+3.1,if(v==0)pale else colour)
      t(xx+5,y,v,7,if(v>=12)"white" else if(v==0)"#83909A" else ink,.5,if(v==0)1 else 2)
    }
    t(xx+5,177,paste0(sum(vals>0),"/6"),7,cols[k],.5,2)
 }
 for(j in 1:3) t(88,138.5+(j-1)*14,c("0 h","4 h","24 h")[j],7)
 t(88,177,"Positive",6.6,grey);t(88,183,"Each row is one library per habitat.",6.5,grey)
 t(88,187,"Counts show pairs, including zeros.",6.5,grey)
 l(1,191,182,191)
 t(2,195,"Panels d–e require exact 21-base contexts at two or more of 35 shared markers, including a transversion.",6.75)
 t(2,199,"A-like and B-like denote local sequence matches. Neither marker pattern assigns a complete genome or a molecular age.",6.55,grey)
}
pdfout <- function(path,h,fn) {
 cairo_pdf(path,width=183/25.4,height=h/25.4,pointsize=10,family="sans")
 fn();invisible(dev.off())
}
pdfout("Figure-7-biology.pdf",202,draw)
svg("Figure-7-biology.svg",width=183/25.4,height=202/25.4,pointsize=10)
draw();invisible(dev.off())
