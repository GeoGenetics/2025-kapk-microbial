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
treepanel <- function(){
 headp(1,4,"a","Methanoflorentales in the Kap København sediments and modern samples")
 t(181,4,"293,676 shared positions",6.9,grey,1)
 X <- function(ma) 5+(4-ma)*19
 Y <- function(i) 16+(19-z$y[i])*3.86
 timeCol <- "#713D70"
 t(5,10,"Conditional chronogram",6.9,font=2)
 t(85,10,"Genome",6.9,font=2)
 t(120,10,"Source",6.9,font=2)
 t(152,10,"B markers",6.6,ink,.5,2)
 t(174,10,"B tract",6.6,ink,.5,2)
 l(2,12.6,182,12.6)
 for(i in c(o,u))r(2,Y(i)-1.85,182,Y(i)+1.85,"#F6EFF6")
 for(i in 0:4)l(X(i),13,X(i),89.5,"#DBE3E6",.65,lty=3)
 l(X(1.92),13,X(1.92),89.5,"#BC91B3",.78,lty=2)
 # Rectangular time tree. Only the outgroup and the edge above the ingroup crown are omitted.
 for(i in setdiff(z$id,c(root,og,crown))) {
    p <- z$parent[i]
    l(X(ages[p]),Y(p),X(ages[p]),Y(i),"#425966",.88)
    l(X(ages[p]),Y(i),X(ages[i]),Y(i),if(i%in%c(o,u))timeCol else "#425966",if(i%in%c(o,u))1.55 else .88)
 }
 for(k in seq_along(tips)){
    i <- tips[k]; y <- Y(i)
    nm <- sub("^spire_mag_00","SPIRE ",z$name[i])
    dot(X(0),y,"#425966",.33)
    t(85,y,nm,6.35)
    t(120,y,loc[k],6.35,grey)
    t(152,y,if(is.na(j[k]))"–" else "48/48",6.4,if(is.na(j[k]))grey else sea,.5)
    col <- switch(status[k],Exact="#D9ECE7",Gap="#FAE8CE","2 changes"="#FAE8CE",pale)
    r(165,y-1.6,182,y+1.6,col)
    t(173.5,y,status[k],6.1,if(status[k]=="Exact")sea else ink,.5)
 }
 for(i in c(o,u)){
    y <- Y(i)
    t(85,y,if(i==o)"119_50  ·  bin_32" else "Pooled  ·  bin_93",6.45,timeCol,0,2)
    t(120,y,"Greenland",6.35,timeCol)
    t(152,y,if(i==o)"0/48" else "–",6.4,timeCol,.5)
    t(173.5,y,if(i==o)"A" else "–¹",6.35,timeCol,.5)
 }
 # Draw the credible interval just below the branch so it cannot mimic an extra edge.
 l(X(ci[2]),Y(u)+.85,X(ci[1]),Y(u)+.85,"#B77FA9",2.5)
 dot(X(ages[u]),Y(u),timeCol,.65)
 dot(X(ages[o]),Y(o),timeCol,.66,15)
 t(X(ages[o])+2,Y(o),"1.92 fixed",6.25,timeCol,0,2)
 t(X(ages[u])+1.8,Y(u)-.35,"1.66",6.25,timeCol,0,2)
 l(X(4),89.5,X(0),89.5,grey)
 for(i in 0:4){l(X(i),89.5,X(i),90.6,grey);t(X(i),92.8,i,6.45,grey,.5)}
 t(43,97,"Time before present (Ma)",6.75,ink,.5)
 t(85,92.9,"bin_93 age, 95% HPD   0.43–2.70 Ma",6.6,timeCol,0,2)
 t(85,97,"¹ The pooled B sequence lies outside bin_93.",6.55,grey)
 t(2,102,"Fixed topology, separate sediment rates. The outgroup is omitted from view. Exact B matches span 330 callable bases without gaps.",6.45,grey)
 l(2,105,182,105)
}
draw <- function(){
 init(233)
 treepanel()
 par(usr=c(0,183,158,-75))
 headp(1,33,"b","Two local patterns across tyrS and aIF1A")
 t(181,33,"48 markers in genomic order   /   dashes indicate masks",6.9,grey,1)
 x <- 41+(1:48-.5)*139/48; half <- 139/96
 for(j in 1:3) {
   w <- which(m$feature==c("TyrRS","intergenic","aIF1A")[j])
   x0 <- min(x[w])-half;x1 <- max(x[w])+half
   r(x0,37,x1,42,c("#D8E6EF","#F1F1EB","#E0E2F2")[j])
   t((x0+x1)/2,39.5,c("tyrS  ·  18","Intergenic  ·  17","aIF1A  ·  13")[j],6.9,ink,.5,if(j==2)1 else 3)
 }
 for(j in 1:3){
   y <- 45+5.25*(j-1); k <- m[[3+j]]
   t(2,y,c("A   119_50, bin_32","B   119_50, unbinned","Pooled, unbinned")[j],6.9,c(A,B,ink)[j],0,if(j==3)1 else 2)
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
 headp(1,73,"c","Support for both patterns in sediment DNA")
 t(181,73,"Minimum to maximum across 47 adjacent links",6.65,grey,1)
 for(j in 1:4){
    x0 <- 13+(j-1)*42.5
    vv <- links[links$sample==libs[j],]
    stopifnot(all(sort(vv$pos1)==m$Opos[1:47]))
    t(x0+17,78.2,libs[j],6.9,font=2,align=.5)
    X <- function(v)x0+log10(1+v)*15.9
    for(v in c(0,5,20,100)){l(X(v),80,X(v),95);t(X(v),97.6,v,6.1,grey,.5)}
    for(k in 1:3){
      w <- list(vv$main,vv$alt,vv$main_alt+vv$alt_main)[[k]]
      y <- 82.4+4.9*(k-1); cc <- c(A,B,"#778B95")[k]
      l(X(min(w)),y,X(max(w)),y,cc,1.25)
      dot(X(median(w)),y,cc,.69)
      if(j==1)t(11.5,y,c("A","B","Mixed")[k],6.5,cc,1,2)
    }
 }
 t(2,102.2,"Distinct read footprints per link on a log(n + 1) scale. Dots mark medians. S17 and 119_50 are extractions of the same specimen.",6.5,grey)
 par(usr=c(0,183,233,0))
 l(1,180,182,180)
 headp(1,185,"d","Co-occurrence in Siberian soil DNA")
 headp(84,185,"e","Related markers in Alaskan tundra RNA")
 t(2,191,"Chersky    /    SRR10489834",6.9,grey)
 for(j in 1:2){
    y <- 198+(j-1)*6.8
    t(2,y,c("A-like","B-like")[j],7,cols[j],0,2)
    r(16,y-1.8,16+dna[j]*.56,y+1.8,cols[j])
    t(18+dna[j]*.56,y,dna[j],7,cols[j],0,2)
 }
 t(2,211,"Qualifying read pairs",6.4,grey)
 t(2,217,"No exact A tract across 335 callable bases.",6.65)
 t(2,221,"35 exact B matches, including 16 BioSamples.",6.65)
 l(79,189,79,222)
 for(k in 1:3)t(114+21*(k-1),191,c("0 h","4 h","24 h")[k],6.6,grey,.5)
 t(175,191,"Positive",6.25,grey,.5)
 for(j in 1:2)for(k in 1:2){
   y <- 196.2+(j-1)*14.4+(k-1)*6.1
   t(82,y,if(k==1)c("Wet sedge","Tussock")[j] else "",6.55,font=2)
   t(105,y,c("A-like","B-like")[k],6.5,cols[k],1,2)
   vals <- mat[(1:6)+(j-1)*6,k]
   for(i in 1:6){
     x <- 109.7+21*((i-1)%/%2)+8.7*((i-1)%%2);v <- vals[i]
     colour <- colorRampPalette(c("#FFFFFF",cols[k]))(21)[v+1]
     r(x-4.1,y-2.65,x+4.1,y+2.65,if(v==0)pale else colour)
     t(x,y,v,6.65,if(v>=12)"white" else if(v==0)"#83909A" else ink,.5,if(v==0)1 else 2)
   }
   t(175,y,paste0(sum(vals>0),"/6"),6.85,cols[k],.5,2)
 }
 t(82,222,"Two libraries per habitat and time point. Each cell gives a read-pair count.",6.5,grey)
 l(1,225,182,225)
 t(2,229,"Panels d–e require exact 21-base contexts at two or more of 35 shared markers, including a transversion. Matches describe local sequences.",6.55,grey)
}
pdfout <- function(path,h,fn) {
 cairo_pdf(path,width=183/25.4,height=h/25.4,pointsize=10,family="sans")
 fn();invisible(dev.off())
}
pdfout("Figure-7-chronogram.pdf",233,draw)
svg("Figure-7-chronogram.svg",width=183/25.4,height=233/25.4,pointsize=10)
draw();invisible(dev.off())
