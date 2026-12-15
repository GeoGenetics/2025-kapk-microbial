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

# Read the exact sites from the alignment, preserving missing and third alleles.
v <- read("differences")
fa <- readLines("inputs/Uboth.fa")
ix <- startsWith(fa,">")
seqs <- vapply(split(fa[!ix],cumsum(ix)[!ix]),paste0,collapse="",FUN.VALUE=character(1))
names(seqs) <- substring(fa[ix],2)
ids <- setdiff(1:20,og)
ids <- ids[order(-z$y[ids])]
bases <- do.call(rbind,strsplit(seqs[z$name[ids]],""))
stopifnot(identical(sort(names(seqs)),sort(tr$tip.label)),ncol(bases)==293676,all(bases %in% c("A","T","C","G","N")),
          as.integer(which(bases["original",]!=bases["long_unmerged",]))==v$joint_column,
          nrow(v)==318,all(v$aligned32!=v$aligned93),
          !any(v$contig32=="k141_72789" & v$position32 %in% 19117:19453))
b <- bases[,v$joint_column]
stopifnot(all(b["original",]==v$aligned32),all(b["long_unmerged",]==v$aligned93))
calls <- matrix(3L,nrow(b),ncol(b),dimnames=dimnames(b))
calls[b=="N"] <- 4L
calls[sweep(b,2,v$aligned32,"==")] <- 1L
calls[sweep(b,2,v$aligned93,"==")] <- 2L
now <- calls[z$name[tips],]
n1 <- colSums(now==1); n2 <- colSums(now==2); nc <- colSums(now!=4)
group <- ifelse(n1==0,3L,ifelse(n2==0,1L,2L))
stopifnot(min(nc)==14,all(n1+n2>0),all(tabulate(group)==c(179,63,76)),
          all(tabulate(group[nc==17])==c(50,2,21)))
# Group by observed sharing, then sort by calls in tree order. No genomic adjacency implied.
idx <- order(group,-n2/pmax(nc,1),-nc,apply(calls,2,paste,collapse=""),v$joint_column)
siteout <- data.frame(display=seq_along(idx),group=c("32 only","both","93 only")[group[idx]],
                      modern32=n1[idx],modern93=n2[idx],called=nc[idx],v[idx,],base::t(b[,idx]),check.names=FALSE)
write.table(siteout,"site-order.tsv",sep="\t",quote=FALSE,row.names=FALSE)
test <- list("All sites"=rep(TRUE,nrow(v)),"At least 14 modern calls"=nc>=14,
             "All 17 modern calls"=nc==17,"Transversions"=v$transversion==1,
             "Without k141_72789"=v$contig32!="k141_72789",
             "Multiple long libraries"=v$U_libraries>1)
rob <- do.call(rbind,lapply(test,function(x)c(sum(x),tabulate(group[x],3))))
colnames(rob) <- c("sites","only32","both","only93")
print(rob)
write.table(data.frame(filter=rownames(rob),rob),"sensitivity.tsv",sep="\t",quote=FALSE,row.names=FALSE)
stopifnot(all(links$main>links$main_alt+links$alt_main),all(links$alt>links$main_alt+links$alt_main))
features <- subset(read("features"),contig=="k141_72789" & topKO%in%c("K01866","K03236"))
stopifnot(all(features$phase==1),identical(features$start,c(18225L,19367L)),
          identical(features$end,c(19256L,19576L)),identical(range(m$Opos),c(19117L,19453L)))
dd <- read("dating")
stopifnot(nrow(dd)==8,all(dd$low_gap<0 & dd$high_gap>0))
ink <- "#1F2223"; grey <- "#555B5B"; faint <- "#DDE1DF"
O <- "#9F4435"; U <- "#347A8D"; A <- "#725796"; B <- "#218369"
other <- "#E6AE39"; missing <- "#E5E5E3"; pal <- c(O,U,other,missing)
letter <- function(x,y,id) t(x,y,id,10.5,ink,0,2)
key <- function(x,y,c,txt,size=7){
 r(x,y-1.08,x+2.25,y+1.08,c)
 t(x+3.45,y,txt,size)
}
band <- function(x,y,val,w,h,cc){
 # Whole runs as vector rectangles. A tiny overlap avoids white PDF seams.
 runs <- rle(val)
 end <- cumsum(runs$lengths)
 r(x+(end-runs$lengths)*w,y-h/2,x+end*w+.012,y+h/2,cc[runs$values])
}
panelTree <- function(){
 letter(1,3.8,"A")
 t(7,3.8,"Conditional chronogram",8.6,font=2)
 letter(85,3.8,"B")
 t(91,3.8,"318 differences across 293,676 aligned bases",8.6,font=2)
 X <- function(q)4+(4-q)*11.5
 Y <- function(i)19+(19-z$y[i])*4.25
 t(52.4,12.7,"Genome",7.1,font=2)
 for(i in 0:4)l(X(i),16.6,X(i),98,if(i==0)"#C9CDCA" else faint,.6,lty=3)
 for(i in setdiff(z$id,c(root,og,crown))) {
    p <- z$parent[i]
    l(X(ages[p]),Y(p),X(ages[p]),Y(i),ink,.77)
    l(X(ages[p]),Y(i),X(ages[i]),Y(i),if(i==o)O else if(i==u)U else ink,if(i%in%c(o,u))1.6 else .77)
 }
 labels <- sub("^spire_mag_","SPIRE ",z$name)
 labels[c(o,u)] <- c("KapK 119_50 (bin_32)","KapK Long pool (bin_93)")
 for(i in ids){
    cc <- if(i==o)O else if(i==u)U else ink
    t(52.4,Y(i),labels[i],if(i%in%c(o,u))6.25 else 6.55,cc,0,if(i%in%c(o,u))2 else 1)
 }
 dot(X(ages[o]),Y(o),O,.68,15)
 t(X(ages[o])+2,Y(o),"1.92 fixed",6.4,O,0,2)
 dot(X(ages[u]),Y(u),U,.73)
 l(X(ci[2]),Y(u)+1.4,X(ci[1]),Y(u)+1.4,U,1.35)
 t(X(ages[u])+1.7,Y(u)-.45,"1.66",6.4,U,0,2)
 l(X(4),98,X(0),98,ink)
 for(i in 0:4){l(X(i),98,X(i),99,ink);t(X(i),101,i,6.6,ink,.5)}
 t(27.5,105.5,"Time before present (Ma)",7.4,ink,.5)
 dot(6,9.3,O,.62,15);t(8.5,9.3,"Fixed age",6.55)
 l(5,13.3,9,13.3,U,1.35);dot(7,13.3,U,.58)
 t(10.5,13.3,"Median and 95% HPD",6.55)
 st <- c(86,86+179*.258+1.05,86+242*.258+2.10)
 for(k in 1:3){
    ix <- idx[group[idx]==k]
    xx <- st[k]; en <- xx+length(ix)*.258
    t((xx+en)/2,9.6,c("119_50 only","Both","Long only")[k],6.6,ink,.5,2)
    t((xx+en)/2,13.2,length(ix),6.6,ink,.5)
    l(xx,15.4,en,15.4,ink,.65)
    for(i in ids)band(xx,Y(i),calls[z$name[i],ix],.258,3.72,pal)
 }
 t(175.5,9.6,"Source",6.5,ink,.5,2);t(175.5,13.2,"locus",6.5,ink,.5,2)
 l(170,15.4,181,15.4,ink,.65)
 for(i in ids){
   stat <- if(i==o)"A" else if(i==u)"No result" else status[match(i,tips)]
   if(i==o){t(173,Y(i),"A",7.2,A,.5,2); t(177,Y(i),"B†",7.2,B,.5,2)}
   else if(i==u)t(175.5,Y(i),"B†",7.2,B,.5,2)
   else if(stat=="No result")t(175.5,Y(i),"–",8,grey,.5)
   else t(175.5,Y(i),if(stat=="Exact")"B" else "B*",7.2,B,.5,2)
 }
 key(86,101,O,"119_50 base");key(109,101,U,"Long base")
 key(132,101,other,"Other");key(147,101,missing,"Uncalled")
 t(86,105.7,"Groups refer to bases observed in the 17 modern genomes",6.5,grey)
 t(86,109.5,"†   Source assembly only, excluded from clock       *   Near match",6.3,grey)
}

panelLocal <- function(){
 letter(1,114,"C"); t(7,114,"Linked variants in Kap København sediment DNA",8.35,font=2)
 X <- function(p)26+84*(p-19117)/336
 x0 <- X(19117); x1 <- X(19453)
 L <- X(features$end[1]); H <- X(features$start[2])
 l(x0,121,x1,121,grey,.8)
 polygon(c(x0,L-2,L,L-2,x0),c(118.7,118.7,121,123.3,123.3),col="#D1D8D6",border=NA)
 r(H,118.7,x1,123.3,"#D1D8D6")
 t((L+x0)/2,121,"tyrS",7.25,ink,.5,3);t((H+x1)/2,121,"aIF1A",7.25,ink,.5,3)
 t((L+H)/2,119.35,"Intergenic",6.4,grey,.5)
 t(23.5,126.6,"48 markers",6.5,ink,1)
 l(X(m$Opos),125,X(m$Opos),128,ink,.6)
 t(23.5,131.5,"S13, 417 bp",6.5,ink,1)
 l(X(m$Opos[5]),131.5,X(m$Opos[37]),131.5,grey,.65,lty=3)
 l(X(m$Opos[seen]),130,X(m$Opos[seen]),133,B,.84)
 r(56.4,129.8,80,133.3,"white");t(68,131.5,"215 bp unread",6.5,grey,.5)
 key(26,137.4,A,"Pattern A");key(48,137.4,B,"Pattern B");key(75,137.4,"#757B7B","Mixed")
 for(i in 1:4){
    d <- subset(links,sample==libs[i])
    d <- d[order(d$pos1),]
    stopifnot(all(d$pos1==m$Opos[-48]),all(d$pos2==m$Opos[-1]))
    y <- 154.5+(i-1)*15
    Y <- function(q)y-12*q/150
    t(7.5,y-5.7,libs[i],6.9,ink,0,2)
    for(n in c(0,100)){
       l(x0,Y(n),x1,Y(n),faint,.6)
       t(24,Y(n),n,6.1,grey,1)
    }
    for(n in c(L,H))l(n,Y(150),n,y,faint,.6,lty=3)
    for(k in 1:3){
      cnt <- list(d$main,d$alt,d$main_alt+d$alt_main)[[k]]
      xx <- X(as.vector(rbind(d$pos1,d$pos2)))
      yy <- Y(rep(cnt,each=2));cc <- c(A,B,"#757B7B")[k]
      polygon(c(x0,xx,x1),c(y,yy,y),col=adjustcolor(cc,.14),border=NA)
      lines(xx,yy,col=cc,lwd=if(k==3).67 else .93,lend=1)
    }
 }
 t(2.4,171,"Distinct footprints per marker pair",7,ink,.5,srt=90)
 for(p in c(19117,19200,19300,19400,19453)){
    l(X(p),199.5,X(p),200.7,ink,.65)
    t(X(p),203,format(p,big.mark=","),6.4,ink,.5)
 }
 t(68,207.5,"Position on k141_72789 (bp)",7.25,ink,.5)
}
panelEco <- function(){
 letter(116,114,"D");t(122,114,"Modern soil DNA",8.35,font=2)
 t(122,120.3,"Chersky, Siberia",7)
 for(i in 1:2){
    y <- 126+5.4*(i-1)
    t(131,y,c("A-like","B-like")[i],6.7,c(A,B)[i],1,2)
    r(133,y-1.6,133+dna[i]*.48,y+1.6,c(A,B)[i])
    t(135+dna[i]*.48,y,dna[i],7,ink)
 }
 t(154,137.3,"Matching read pairs",7.1,ink,.5)
 letter(116,146,"E");t(122,146,"Modern tundra RNA",8.35,font=2)
 t(122,152,"Alaska",7)
 key(145,152,A,"A-like");key(163,152,B,"B-like")
 YY <- function(v)192-4*v
 for(k in 1:2){
   x <- 126.5+(k-1)*29
   t(x+12.3,158,c("Wet sedge","Tussock")[k],7.05,ink,.5,2)
   for(i in c(0,2,4,6)){
     l(x,YY(i),x+24.6,YY(i),if(i==0)grey else faint,.65)
     if(k==1)t(x-1.6,YY(i),i,6.4,ink,1)
   }
   for(i in 1:3){
     id <- (k-1)*6+(i-1)*2+1:2
     xx <- x+(i-.5)*8.2
     for(h in 1:2){
       xj <- xx+c(-1.85,1.85)[h]+c(-.85,.85)
       vals <- mat[id,h]*1e7/eco$spots[id]
       cc <- c(A,B)[h]
       l(xj,192,xj,YY(vals),cc,.94)
       points(xj,YY(vals),pch=21,bg=ifelse(vals==0,"white",cc),col=cc,cex=.53,lwd=.73)
     }
     t(xx,196,c("0","4","24")[i],6.65,ink,.5)
   }
   t(x+12.3,207.5,paste0(sum(mat[(k-1)*6+1:6,2]>0),"/6 B-like"),6.85,B,.5,2)
 }
 t(117.6,177,"Pairs per 10 million",7,ink,.5,srt=90)
 t(153.5,201,"Incubation time (h)",7.15,ink,.5)
}
render <- function(stem,height,draw){
 for(device in c("pdf","svg")){
   fn <- if(device=="pdf")cairo_pdf else svg
   fn(paste0(stem,".",device),width=183/25.4,height=height/25.4,pointsize=10,family="sans")
   init(height);draw();invisible(dev.off())
 }
}
render("Figure-7",212,function(){panelTree();panelLocal();panelEco()})

# Repeat counts across levels of panel coverage and reference jackknifes.
drop <- do.call(rbind,lapply(seq_along(tips),function(i){
 rem <- now[-i,,drop=FALSE]
 data.frame(removed=rownames(now)[i],both=sum(colSums(rem==1)>0 & colSums(rem==2)>0))
}))
write.table(drop,"leave-one-out.tsv",sep="\t",quote=FALSE,row.names=FALSE)
print(range(drop$both))
tiporder <- z$name[ids]
d <- read.delim("differences.tsv")
vs <- read.delim("modern.tsv")
stopifnot(nrow(d)==171,all(vs$contrast==vs$U-vs$O),all(vs$contrast>0))
pairPlot <- function(){
 letter(1,4,"A");t(7,4,"Genome comparisons on shared callable sites",8.6,font=2)
 letter(105,4,"B");t(111,4,"Modern sampling at the 318 sites",8.35,font=2)
 D <- matrix(NA,19,19,dimnames=list(tiporder,tiporder))
 for(i in 1:nrow(d))D[d$a[i],d$b[i]] <- D[d$b[i],d$a[i]] <- d$perkb[i]
 ramp <- colorRampPalette(c("#163E52","#358798","#8DBEB6","#F5E9B9","#DC895A","#8E3226"),space="Lab")(256)
 Z <- function(q)pmax(0,pmin(1,log(q/.75)/log(20/.75)))
 colD <- function(q)ramp[1+round(255*Z(q))]
 labs <- sub("^spire_mag_","SPIRE ",tiporder)
 labs[3:4] <- c("KapK 119_50","KapK Long pool")
 stopifnot(all(tiporder[3:4]==c("original","long_unmerged")))
 for(i in 1:19){
   y <- 14+3.45*(i-1)
   t(30,y,labs[i],6.1,c(O,U,"#292C2C")[match(i,3:4,nomatch=3)],1,if(i%in%3:4)2 else 1)
   t(32.3+3.45*(i-1),9,i,6,grey,.5)
   t(99,y,i,6,grey,.5)
   for(j in setdiff(1:19,i)){
      x <- 32.3+3.45*(j-1)
      r(x-1.65,y-1.65,x+1.65,y+1.65,colD(D[i,j]))
   }
 }
 for(i in 3:4){
    x <- 32.3+3.45*(7-i-1);y <- 14+3.45*(i-1)
    rect(x-1.71,y-1.71,x+1.71,y+1.71,col=NA,border="black",lwd=1.35)
 }
 x <- 31+65*(0:255)/256
 r(x,81,x+.28,83.5,ramp)
 t(31+65*Z(c(.75,1,2,5,10,20)),87,c(.75,1,2,5,10,20),6.6,ink,.5)
 t(63.5,92,"Differences per kb (log scale)",7.4,ink,.5)
 key(107,11,O,"119_50 only",6.4);key(129,11,"#525356","Both",6.4);key(143,11,U,"Long only",6.4)
 for(i in 14:17){
    d0 <- tabulate(group[nc==i],3); y <- 21+(i-14)*16.2
    t(114,y,i,7,ink,1)
    start <- 116
    for(k in 1:3){
      end <- start+d0[k]*.30
      r(start,y-3.85,end,y+3.85,c(O,"#525356",U)[k])
      start <- end
    }
    t(180,y,paste(d0,collapse=" / "),6.5,ink,1)
 }
 t(107,46,"Modern genomes with a call",7,ink,.5,srt=90)
 for(i in seq(0,140,35))t(116+.30*i,79,i,6.6,ink,.5)
 t(136.5,84,"Number of sites",7.1,ink,.5)
 t(107,92,sprintf("Omitting one genome leaves %d–%d shared sites.",min(drop$both),max(drop$both)),6.7,grey)
 letter(1,103,"C");t(7,103,"Differences from each modern genome",8.4,font=2)
 letter(105,103,"D");t(111,103,"Conditional age difference",8.4,font=2)
 key(32,110,O,"KapK 119_50");key(59,110,U,"KapK Long pool")
 X <- function(q)32+log(q)/log(16)*62
 for(i in c(1,2,4,8,16)){
    l(X(i),115,X(i),181,faint,.7)
    t(X(i),185,i,6.6,ink,.5)
 }
 for(i in setdiff(1:19,3:4)){
    y <- 117+3.9*(i-1-2*(i>4)); e <- vs[match(tiporder[i],vs$tip),]
    t(30,y,labs[i],6.3,ink,1)
    xy <- X(c(e$O,e$U)/e$sites*1000)
    l(xy[1],y,xy[2],y,grey)
    dot(xy[1],y-.45,O,.58,15);dot(xy[2],y+.45,U,.62)
 }
 t(63,190,"Differences per kb (log scale)",7.2,ink,.5)
 X <- function(q)130+(q+3)*7
 key(108,110,"#A6ABA8","Prior");key(135,110,ink,"Posterior")
 l(X(0),114,X(0),181,grey,.8,lty=2)
 for(i in 1:4){
    y <- 121+(i-1)*17
    t(107,y,c("Shared","Separate","Free 2.7","Free 5.4")[i],6.85)
    for(j in 1:2){
       a <- subset(dd,model==c("L","OL","F27","F54")[i] & mode==c("prior","data")[j])
       col <- c("#A6ABA8",ink)[j];yy <- y+c(-1.85,1.85)[j]
       l(X(a$low_gap),yy,X(a$high_gap),yy,col,1.1);dot(X(a$age_gap),yy,col,.76)
    }
 }
 for(i in -3:4)t(X(i),185,i,6.7,ink,.5)
 t(146,190,"119_50 age minus Long age (Myr)",7.1,ink,.5)
 t(4,199,"A–C   All 17 modern genomes and both KapK reconstructions use the same alignment. Each pair uses its callable subset.",6.7,grey)
 t(4,204,"D   Medians and 95% highest density intervals. Positive values indicate a younger Long pool under the chosen clock.",6.7,grey)
}
render("Figure-7-controls",209,pairPlot)
