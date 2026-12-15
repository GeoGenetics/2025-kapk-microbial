source("chronogram.R")
d <- read("differences")
d <- d[order(d$joint_column),]
stopifnot(nrow(d)==318,!anyDuplicated(d$joint_column),sum(d$both53)==130,
          sum(d$distinct_samples)==81,sum(d$transversion)==119,
          sum(d$transversion*d$both53)==53,
          !any(d$contig32=="k141_72789" & d$position32>=19117 & d$position32<=19453))
ids <- readLines("inputs/Uboth.fa")
nm <- startsWith(ids,">")
aln <- vapply(split(ids[!nm],cumsum(nm)[!nm]),paste0,collapse="",FUN.VALUE=character(1))
names(aln) <- substring(ids[nm],2)
stopifnot(setequal(names(aln),tr$tip.label),all(nchar(aln)==293676),
          all(which(strsplit(aln["original"],"")[[1]]!=strsplit(aln["long_unmerged"],"")[[1]])==d$joint_column))
sheet10 <- function(){
 init(125)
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

 t(2,32,"The 53-genome ingroup screen records both states at 130 of 318 sites and 53 of 119 transversions.",7.1)
 t(2,38,"After removing k141_72789, both states recur at 100 of 284 sites. None of the 318 differences lies inside the focal tract.",7.1)
 t(2,44,"The 53-genome screen and the 17 modern genomes in the chronogram use different sample sets.",7.1,grey)
 par(usr=c(0,183,145,20))
 headp(1,73,"b","Both patterns are supported across all 47 neighbouring marker pairs")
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

 t(2,119,"Each line counts distinct read offsets and orientations per adjacent marker pair on a log(n + 1) scale.",7)
 t(2,125,"Mixed links join an A marker to a B marker or the reverse. Links and footprints overlap. They do not measure strain proportions.",7)
 t(2,131,"S13, S16 and S17 aggregate preparation types within specimen. Only the long unmerged libraries contributed to bin_93.",7)
 t(2,137,"The 119_50 and S17 extractions share material. See S7 for evidence within each preparation.",7,grey)
}
pdfout("supplement/S10-recurrence.pdf",125,sheet10)
