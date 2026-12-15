#!/usr/bin/env Rscript
# Run in the directory containing inputs/. Requires ape and R Cairo support.
read <- function(n) read.delim(paste0("inputs/",n,".tsv"),check.names=FALSE)
treefile <- "inputs/OL.mcc.tree"
sha <- strsplit(system2("sha256sum",treefile,stdout=TRUE)," ")[[1]][1]
stopifnot(identical(sha,subset(read("sources"),file=="clocks/fixed/chronogram/OL.mcc.tree")$sha256))
tr <- ape::ladderize(ape::read.nexus(treefile))
z <- subset(read("nodes"),model=="OL")
clock <- subset(read("dating"),model=="OL" & mode=="data")
depth <- ape::node.depth.edgelength(tr)
ages <- (max(depth)-depth)/1e6
stopifnot(length(tr$tip.label)==20,identical(tr$tip.label,z$name[1:20]),
          identical(tr$edge[,1],z$parent[tr$edge[,2]]),max(abs(ages-z$age))<1e-8)
u <- match("long_unmerged",tr$tip.label)
o <- match("original",tr$tip.label)
og <- match("outgroup_GCA963719035",tr$tip.label)
root <- which(is.na(z$parent))
crown <- setdiff(z$id[which(z$parent==root)],og)
stopifnot(length(crown)==1,z$parent[og]==root,z$parent[u]!=z$parent[o],
          abs(ages[o]-1.92)<1e-8,abs(ages[u]-clock$bin93)<1e-8)
# The annotated NEXUS gives marginal tip intervals. Use them only for the corresponding tips.
treeLine <- grep("^tree ",readLines(treefile),value=TRUE)
tipHPD <- function(i){
  pattern <- paste0("[(,]",i,"\\[&[^]]*height_95%_HPD=\\{([^}]+)\\}")
  hit <- regmatches(treeLine,regexec(pattern,treeLine))[[1]]
  stopifnot(length(hit)==2)
  as.numeric(strsplit(hit[2],",")[[1]])/1e6
}
ci <- tipHPD(u)
stopifnot(max(abs(tipHPD(o)-1.92))<1e-8, max(abs(ci-c(clock$low93,clock$high93)))<.001)
tips <- setdiff(1:20,c(o,u,og))
info <- read("Reference-affinity_habitats")
tract <- read("tract")
exact <- read("exact")
s <- subset(tract,target=="alternative" & reference %in% z$name[tips])
stopifnot(!anyDuplicated(s$reference),!anyDuplicated(info$reference))
j <- match(z$name[tips],s$reference)
geo <- info[match(z$name[tips],info$reference),]
stopifnot(!anyNA(geo$reference),!anyDuplicated(geo$BioSample))
loc <- ifelse(grepl("Tibetan",geo$location),"Tibetan Plateau",
              ifelse(grepl("Alaska",geo$location),"Alaska",ifelse(geo$location=="USA","USA","Other")))
status <- ifelse(is.na(j),"No result",ifelse(s$exact[j]==330 & s$gap_columns[j]==0,"Exact",
          ifelse(s$gap_columns[j]>0,"Gap","2 changes")))
stopifnot(all(s$aligned_callable==330),all(s$alt_markers==48),all(s$called_markers==48),
          sum(status=="Exact")==13,sum(status=="No result")==2,
          all(s$mismatches[j[status=="2 changes"]]==2),sum(status=="2 changes")==1,
          sum(status=="Gap")==1,s$gap_columns[j[status=="Gap"]]==3,
          setequal(geo$reference[status=="Exact"],intersect(geo$reference,exact$reference)))
audit <- data.frame(reference=geo$reference,BioSample=geo$BioSample,location=geo$location,
                    matched_markers=s$alt_markers[j],callable=s$aligned_callable[j],
                    matches=s$exact[j],mismatches=s$mismatches[j],gap_columns=s$gap_columns[j],
                    status=status)
write.table(audit[order(-z$y[tips]),],"tree-locus.tsv",sep="\t",row.names=FALSE,quote=FALSE)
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
stopifnot(all(m$long_unmerged=="N" | m$long_unmerged==m[["119_50_short"]]),sum(m$long_unmerged=="N")==2,
          all(m[["119_50_main"]]!=m[["119_50_short"]]),nrow(m)==48,all(m$Opos==a$main_pos),nrow(links)==188,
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
libs <- c("119_50","S17","S13","S16")
cloud <- "#E9EDF0"
tintA <- "#E1EDF8";tintB <- "#FCE8DC"
accent <- "#683E76"
muted <- "#5A6D79"
openPoint <- function(x,y,c,p=21,sz=.71)points(x,y,pch=p,col=c,bg="white",cex=sz,lwd=1.1)
panelA <- function(){
 headp(1,4,"a","Two sequence patterns at a translation locus in Kap København sediment")
 t(182,4,"48 markers in sequence order",6.8,grey,1)
 x <- 45+((1:48)-.5)*136/48
 for(j in 1:3){
   w <- which(m$feature==c("TyrRS","intergenic","aIF1A")[j])
   from <- min(x[w])-1.3;to <- max(x[w])+1.3
   r(from,8,to,13,c("#DDE8EB","#F1F1E9","#DDE8EB")[j])
   t((from+to)/2,10.5,c("tyrS","Intergenic","aIF1A")[j],7.1,ink,.5,if(j==2)1 else 3)
 }
 for(j in 1:3){
   y <- 16.4+5.25*(j-1); k <- m[[3+j]]
   t(2,y,c("A   119_50  ·  bin_32","B   119_50  ·  unbinned","Pooled long  ·  unbinned")[j],6.9,c(A,B,ink)[j],0,if(j==3)1 else 2)
   r(x-1.30,y-2.22,x+1.30,y+2.22,ifelse(k=="N",cloud,if(j==1)tintA else tintB))
   t(x,y,ifelse(k=="N","–",k),6.55,ifelse(k=="N",grey,if(j==1)A else B),.5,2)
 }
 t(2,33,"S13  ·  417 bp insert",7,font=2)
 l(x[5],33,x[37],33,muted,.9,lty=3)
 r(x[seen]-1.29,31.7,x[seen]+1.29,34.4,B)
 r(82,30.6,123,35.6,"white")
 t(102.5,33,"215 bp unsequenced",6.9,ink,.5)
 t(45,37.7,"5 B markers",6.4,B);t(181,37.7,"12 B markers",6.4,B,1)
 t(2,42.4,"The pooled contig matches B at 46 callable markers. Two positions are masked (–). This contig lies outside bin_93.",6.85,grey)
 l(1,46,182,46)
}
panelB <- function(){
 headp(1,51,"b","Conditional chronogram of Methanoflorentales")
 X <- function(ma) 5+(4-ma)*15.9
 Y <- function(i) 62+(19-z$y[i])*3.72
 t(5,56.8,"Time before present (Ma)",6.75,grey)
 t(71,56.8,"Genome",6.75,grey)
 t(108,56.8,"Locus",6.75,grey,.5)
 l(2,59.1,114,59.1)
 for(i in c(o,u))r(2,Y(i)-1.77,114,Y(i)+1.77,"#F5F0F6")
 for(i in 0:4)l(X(i),60,X(i),131,"#D8E0E2",.7,lty=3)
 l(X(1.92),60,X(1.92),131,"#C5ADCC",.75,lty=2)
 for(i in setdiff(z$id,c(root,og,crown))) {
    p <- z$parent[i]
    l(X(ages[p]),Y(p),X(ages[p]),Y(i),"#354F60",.84)
    l(X(ages[p]),Y(i),X(ages[i]),Y(i),if(i%in%c(o,u))accent else "#354F60",if(i%in%c(o,u))1.6 else .84)
 }
 sym <- function(x,y,s){
    if(s=="Exact")dot(x,y,B,.70)
    else if(s=="A")dot(x,y,A,.68,15)
    else if(s=="No result")t(x,y,"–",7,grey,.5)
    else openPoint(x,y,muted,23,.81)
 }
 for(k in seq_along(tips)){
    i <- tips[k];y <- Y(i)
    t(71,y,sub("^spire_mag_00","SPIRE ",z$name[i]),6.55)
    sym(108,y,status[k])
 }
 t(71,Y(o),"119_50  ·  bin_32",6.65,accent,0,2);sym(108,Y(o),"A")
 t(71,Y(u),"Pooled  ·  bin_93",6.65,accent,0,2);sym(108,Y(u),"No result")
 dot(X(ages[o]),Y(o),accent,.66,15)
 t(X(ages[o])+2,Y(o),"1.92 fixed",6.45,accent,0,2)
 dot(X(ages[u]),Y(u),accent,.66)
 t(X(ages[u])+1.7,Y(u)-.1,"1.66",6.45,accent,0,2)
 l(X(ci[2]),Y(u)+1.10,X(ci[1]),Y(u)+1.10,"#A780B4",1.9)
 l(X(4),131,X(0),131,grey)
 for(i in 0:4){l(X(i),131,X(i),132,grey);t(X(i),134.2,i,6.6,grey,.5)}
 t(71,134,"95% HPD   0.43–2.70 Ma",6.45,accent)
 sym(4,140,"A");t(7,140,"A",6.65)
 sym(16,140,"Exact");t(19,140,"Exact B",6.65)
 sym(36,140,"Gap");t(39,140,"B with gap or substitutions",6.65)
 sym(86,140,"No result");t(89,140,"Unresolved",6.65)
 t(2,145,"Fixed topology, separate sediment rates. Outgroup omitted from view.",6.55,grey)
}
panelC <- function(){
 headp(118,51,"c","Sediment DNA linkage")
 t(120,56.8,"Footprints per adjacent marker pair",6.7,grey)
 l(120,59.1,181,59.1)
 X <- function(v)134+log10(1+v)*20.1
 for(v in c(0,5,20,100)){l(X(v),61,X(v),130,cloud,.86);t(X(v),134,v,6.6,grey,.5)}
 for(i in 1:4){
    y <- 63.5+(i-1)*17.2
    t(120,y,libs[i],7.1,font=2)
    vv <- links[links$sample==libs[i],];vv <- vv[order(vv$pos1),]
    stopifnot(all(vv$pos1==m$Opos[1:47]),all(vv$pos2==m$Opos[2:48]),
              all(pmin(vv$main,vv$alt)>vv$main_alt+vv$alt_main))
    for(k in 1:3){
      w <- list(vv$main,vv$alt,vv$main_alt+vv$alt_main)[[k]]
      yy <- y+3.45*k; cc <- c(A,B,"#788791")[k]
      t(132,yy,c("A","B","Mixed")[k],6.25,cc,1,2)
      l(X(min(w)),yy,X(max(w)),yy,cc,1.30)
      dot(X(median(w)),yy,cc,.71)
    }
    if(i!=4)l(120,y+13.5,181,y+13.5,cloud)
 }
 l(118,62,118,77,"#76909D",1.05);l(118,79,118,93,"#76909D",1.05)
 t(120,140,"Median and range over 47 links",6.65,grey)
 t(120,145,"119_50 and S17 share material.",6.55,grey)
}
breadth <- read.delim("marker-breadth.tsv")
stopifnot(isTRUE(all.equal(q,breadth[,names(q)],check.attributes=FALSE)))
rna <- merge(eco[,c("run","soil","time","rep","spots")],subset(breadth,run!="Chersky" & path!="mixed"),by="run")
rna$per_10M <- rna$with_tv*1e7/rna$spots
stopifnot(nrow(rna)==24,all(rna$per_10M<7),
          all(rna$with_tv[rna$path=="A"]==mat[match(rna$run[rna$path=="A"],eco$run),1]),
          all(rna$with_tv[rna$path=="B"]==mat[match(rna$run[rna$path=="B"],eco$run),2]))
write.table(rna,"RNA-depth.tsv",sep="\t",quote=FALSE,row.names=FALSE)
panelDE <- function(){
 l(1,149,182,149)
 headp(1,154,"d","Siberian soil DNA")
 headp(69,154,"e","Alaskan tundra RNA")
 t(2,160,"Chersky   /   SRR10489834",6.9,grey)
 t(2,167,"Matching read pairs",6.85,font=2)
 for(j in 1:2){
    y <- 173+(j-1)*7
    t(2,y,c("A-like","B-like")[j],7,cols[j],0,2)
    l(16,y,58,y,faint,.7)
    l(16,y,16+dna[j]*.46,y,cols[j],1.2)
    openPoint(16+dna[j]*.46,y,cols[j],c(21,24)[j],.90)
    t(62,y,dna[j],7,ink,1,2)
 }
 t(2,189,"Markers per matching pair",6.8,font=2)
 t(2,194,"Median (range)",6.5,grey)
 for(j in 1:2){
    w <- subset(breadth,run=="Chersky" & path==c("A","B")[j])
    t(2,199+5*(j-1),c("A-like","B-like")[j],6.9,cols[j],0,2)
    t(62,199+5*(j-1),sprintf("%g  (%d–%d)",w$median_markers,w$low,w$high),7,ink,1)
 }
 l(66,158,66,213)
 X <- function(v)101+8*v
 for(k in 1:2){
   xx <- 127+22*(k-1)
   openPoint(xx,154,cols[k],c(21,24)[k],.8)
   t(xx+2,154,c("A-like","B-like")[k],6.7,cols[k])
 }
 t(69,160,"Habitat",6.5,grey);t(94,160,"Time",6.5,grey,.5)
 t(128,160,"Matches per 10 million read pairs",6.5,grey,.5)
 t(171,160,"Pairs (A / B)",6.35,grey,.5)
 y <- 165+(0:11)*3.84+rep(c(0,2.4),each=6)
 for(j in c(1,3,5,7,9,11)){
   if(j%in%c(1,5,9))r(89,y[j]-1.85,181,y[j+1]+1.85,pale)
   t(94,mean(y[j:(j+1)]),c("0 h","4 h","24 h")[((j-1)%/%2)%%3+1],6.6,grey,.5)
 }
 for(j in 1:2){
    yy <- y[1+(j-1)*6]
    t(69,yy+4,c("Wet sedge","Tussock")[j],6.85,ink,0,2)
    t(69,yy+9,c("6/6 B-like","1/6 B-like")[j],6.55,B)
    t(69,yy+13.5,c("2/6 A-like","0/6 A-like")[j],6.55,A)
 }
 for(v in c(0,2,4,6)){l(X(v),163,X(v),211,cloud);t(X(v),214.4,v,6.45,grey,.5)}
 l(69,187.35,181,187.35,"#CBD6DC")
 for(j in 1:12){
    for(k in 1:2){
      value <- mat[j,k]*1e7/eco$spots[j]
      if(value>0)openPoint(X(value),y[j],cols[k],c(21,24)[k],.80)
    }
    t(171,y[j],paste(mat[j,1],mat[j,2],sep=" / "),6.5,if(any(mat[j,]>0))ink else muted,.5)
 }
 t(2,211,"53.54 million sequenced pairs",6.55,grey)
 l(1,218,182,218)
 t(2,222,"A-like and B-like pairs match at least two of 35 shared markers, including a transversion. Each RNA row represents one library.",6.7,grey)
}
draw <- function(){
 init(225)
 panelA()
 panelB()
 panelC()
 panelDE()
}
pdfout <- function(path,h,fn) {
 cairo_pdf(path,width=183/25.4,height=h/25.4,pointsize=10,family="sans")
 fn();invisible(dev.off())
}
pdfout("Figure-7-review.pdf",225,draw)
svg("Figure-7-review.svg",width=183/25.4,height=225/25.4,pointsize=10)
draw();invisible(dev.off())
