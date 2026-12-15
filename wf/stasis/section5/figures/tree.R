#!/usr/bin/env Rscript
# Draw the frozen substitution tree independently of BEAST median node heights.
path <- "inputs/full17_test.nwk"
stopifnot(strsplit(system2("sha256sum",path,stdout=TRUE)," ")[[1]][1]=="160c015a486c816f14bfdd5361a0091a375762f416120898f774b8ac5af66b2f")
phy <- ape::read.tree(path)
modern <- read.delim("modern.tsv")
hab <- read.delim("tree-locus.tsv")
stopifnot(setequal(phy$tip.label,c(modern$tip,"original","long_unmerged","outgroup_GCA963719035")))
d <- ape::reorder.phylo(ape::drop.tip(phy,"outgroup_GCA963719035"),"cladewise")
loc <- hab$location[match(d$tip.label,hab$reference)]
labels <- sub("^spire_mag_","SPIRE ",d$tip.label)
who <- match(c("original","long_unmerged"),d$tip.label)
labels[who] <- c("KapK 119_50","KapK Long pool")
loc <- ifelse(grepl("Alaska",loc),"Alaska",ifelse(grepl("Tibetan",loc),"Tibetan Plateau","USA"))
loc[who] <- "Greenland"
n <- ape::Ntip(d)
ed <- d$edge; tip <- ed[ed[,2]<=n,2]
depth <- ape::node.depth.edgelength(d)
yy <- numeric(length(depth));yy[tip] <- 19+(seq_len(n)-1)*5.35
for(i in unique(rev(ed[,1])))yy[i] <- mean(range(yy[ed[ed[,1]==i,2]]))
stopifnot(all(yy>0),all(depth>=0),length(tip)==19)
xx <- 3+depth/max(depth)*62
O <- "#9F4435"; U <- "#347A8D";ink <- "#1F2223";faint <- "#DADDDC"
col <- rep(ink,length(depth));col[who] <- c(O,U)
lab <- function(x,y,s,size=7,cc=ink,adj=0,font=1)text(x,y,s,col=cc,cex=size/10,adj=c(adj,.5),font=font)
draw10 <- function(){
 par(mar=rep(0,4),xaxs="i",yaxs="i",xpd=NA)
 plot.new();plot.window(c(0,183),c(138,0))
 lab(1,4,"A",10.5,font=2);lab(7,4,"Substitution tree and sampling locations",8.35,font=2)
 lab(122,4,"B",10.5,font=2);lab(128,4,"Excess mismatches to Long pool",8.15,font=2)
 lab(68,12,"Genome",7,font=2);lab(96,12,"Location",7,font=2)
 lab(123,12,"All sites",6.6);points(121,12,pch=16,cex=.65,col=ink)
 lab(141,12,"Transversions",6.6);points(139,12,pch=1,cex=.65,col=U)
 X <- function(v)128+v*.39
 for(k in c(0,40,80,120)){
    segments(X(k),16,X(k),118,col=if(k==0)"#929898" else faint,lwd=.66,lty=if(k==0)2 else 1)
    lab(X(k),121,k,6.65,adj=.5)
 }
 for(i in 1:nrow(ed)){
    u <- ed[i,1];v <- ed[i,2]
    segments(xx[u],yy[u],xx[u],yy[v],lwd=.75,col=ink)
    segments(xx[u],yy[v],xx[v],yy[v],lwd=if(v%in%who)1.3 else .78,col=col[v])
 }
 for(i in 1:n){
    y <- yy[i];j <- match(d$tip.label[i],modern$tip)
    segments(xx[i],y,66,y,col="#C0C5C5",lty=3,lwd=.58)
    points(xx[i],y,pch=16,cex=if(i%in%who).7 else .4,col=col[i])
    lab(68,y,labels[i],6.55,col[i],font=if(i%in%who)2 else 1)
    lab(96,y,loc[i],6.4,col[i])
    if(is.na(j))next
    a <- X(modern$contrast[j]);b <- X(modern$transversion[j])
    segments(a,y,b,y,col="#8E9896",lwd=.7)
    points(a,y,col=ink,pch=16,cex=.68)
    points(b,y,col=U,bg="white",pch=21,cex=.61,lwd=.9)
 }
 segments(3,123,3+.002*62/max(depth),123,lwd=1.1,col=ink)
 lab(3,128,"0.002 substitutions per site",7)
 lab(151,127,"Long pool minus 119_50",7.1,adj=.5)
 lab(151,131.5,"(mismatch count)",6.8,adj=.5)
}
for(type in c("pdf","svg")){
 fn <- if(type=="pdf")cairo_pdf else svg
 fn(paste0("S10.",type),width=183/25.4,height=138/25.4,pointsize=10)
 draw10();invisible(dev.off())
}
